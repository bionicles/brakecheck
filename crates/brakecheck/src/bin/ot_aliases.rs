//! Emit the name-resolution sidecar, `data/opentargets_aliases.json`,
//! from the Open Targets Platform bulk release (Parquet, release
//! 26.12) already downloaded under `data/opentargets-full/`.
//!
//! The resolver (brakecheck::resolve) builds its candidate set
//! from the opened store and enriches each candidate with the
//! aliases filed here, keyed by the same ids the store carries:
//!
//!   drugs    — drug_molecule: canonical `name` + ChEMBL `id`,
//!              aliases from the `synonyms` and `tradeNames`
//!              label lists.
//!   genes    — target: `approvedSymbol` (+ Ensembl `id`),
//!              aliases from `symbolSynonyms` (the dataset's
//!              previous symbols), `synonyms`, `nameSynonyms`
//!              (protein names) and the `approvedName` itself.
//!   diseases — disease: `name` + `id`, aliases from the
//!              exactSynonyms / relatedSynonyms / narrowSynonyms /
//!              broadSynonyms string lists.
//!
//! Every entry is emitted (not just the loaded layer): the
//! sidecar only ever enriches candidates that exist in the
//! store, so extra entries are inert. Aliases equal to the
//! canonical name (case-insensitively) are dropped, and each
//! alias list is deduped and sorted for a deterministic file.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::path::PathBuf;

use parquet::file::reader::{FileReader, SerializedFileReader};
use parquet::record::{Field, Row};
use serde_json::{json, Map, Value};

type BoxErr = Box<dyn std::error::Error + Send + Sync>;

fn col<'a>(row: &'a Row, name: &str) -> Option<&'a Field> {
    row.get_column_iter()
        .find(|(n, _)| n.as_str() == name)
        .map(|(_, f)| f)
}

fn as_str(f: &Field) -> Option<&str> {
    match f {
        Field::Str(s) => Some(s.as_str()),
        _ => None,
    }
}

fn get_str(row: &Row, name: &str) -> Option<String> {
    col(row, name).and_then(as_str).map(str::to_string)
}

/// A plain list-of-strings column (the disease synonym lists).
fn get_str_list(row: &Row, name: &str) -> Vec<String> {
    match col(row, name) {
        Some(Field::ListInternal(items)) => items
            .elements()
            .iter()
            .filter_map(as_str)
            .map(str::to_string)
            .collect(),
        _ => Vec::new(),
    }
}

/// A list-of-structs column whose elements carry a `label`
/// (drug_molecule synonyms/tradeNames, target *Synonyms).
fn get_label_list(row: &Row, name: &str) -> Vec<String> {
    match col(row, name) {
        Some(Field::ListInternal(items)) => items
            .elements()
            .iter()
            .filter_map(|f| match f {
                Field::Group(g) => get_str(g, "label"),
                _ => None,
            })
            .collect(),
        _ => Vec::new(),
    }
}

fn read_rows(path: &PathBuf) -> Result<Vec<Row>, BoxErr> {
    let reader = SerializedFileReader::new(File::open(path)?)?;
    let iter = reader.get_row_iter(None)?;
    let mut rows = Vec::new();
    for r in iter {
        rows.push(r?);
    }
    Ok(rows)
}

/// Dedup + sort, dropping anything equal to the canonical name.
fn clean_aliases(canonical: &str, raw: Vec<String>) -> Vec<String> {
    let canon = canonical.to_lowercase();
    let set: BTreeSet<String> = raw
        .into_iter()
        .map(|a| a.trim().to_string())
        .filter(|a| !a.is_empty() && a.to_lowercase() != canon)
        .collect();
    set.into_iter().collect()
}

fn main() -> Result<(), BoxErr> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let repo = root.join("../../data");
    let data_dir = if repo.join("opentargets-full").exists() || repo.join("edges.json").exists() {
        repo
    } else {
        root.join("../../../data")
    };
    let ot_dir = data_dir.join("opentargets-full");
    let pq = |name: &str| ot_dir.join(name).join("00000000.parquet");

    // ---- drugs: drug_molecule --------------------------------------
    let mol_rows = read_rows(&pq("drug_molecule"))?;
    let mut drugs: Vec<Value> = Vec::new();
    let (mut d_syn, mut d_trade, mut d_with_alias) = (0usize, 0usize, 0usize);
    for r in &mol_rows {
        let (Some(id), Some(name)) = (get_str(r, "id"), get_str(r, "name")) else {
            continue;
        };
        let syn = get_label_list(r, "synonyms");
        let trade = get_label_list(r, "tradeNames");
        d_syn += syn.len();
        d_trade += trade.len();
        let aliases = clean_aliases(&name, [syn, trade].concat());
        if !aliases.is_empty() {
            d_with_alias += 1;
        }
        drugs.push(json!({"id": id, "name": name, "aliases": aliases}));
    }
    let d_total: usize = drugs
        .iter()
        .map(|d| d["aliases"].as_array().map_or(0, Vec::len))
        .sum();
    println!(
        "drug_molecule: {} rows -> {} drug entries; raw labels: {} synonyms + {} tradeNames; \
         {} aliases kept after dedup, {} drugs carry at least one",
        mol_rows.len(),
        drugs.len(),
        d_syn,
        d_trade,
        d_total,
        d_with_alias
    );

    // ---- genes: target ----------------------------------------------
    // Keyed by approved symbol: several Ensembl ids can share one
    // symbol, so aliases merge per symbol (first id wins).
    let target_rows = read_rows(&pq("target"))?;
    let mut gene_aliases: BTreeMap<String, (String, BTreeSet<String>)> = BTreeMap::new();
    let (mut g_prev, mut g_syn, mut g_prot) = (0usize, 0usize, 0usize);
    let mut g_no_symbol = 0usize;
    for r in &target_rows {
        let (Some(id), Some(symbol)) = (get_str(r, "id"), get_str(r, "approvedSymbol")) else {
            g_no_symbol += 1;
            continue;
        };
        if symbol.is_empty() {
            g_no_symbol += 1;
            continue;
        }
        let prev = get_label_list(r, "symbolSynonyms");
        let syn = get_label_list(r, "synonyms");
        let prot = get_label_list(r, "nameSynonyms");
        g_prev += prev.len();
        g_syn += syn.len();
        g_prot += prot.len();
        let entry = gene_aliases
            .entry(symbol.clone())
            .or_insert_with(|| (id.clone(), BTreeSet::new()));
        for a in [prev, syn, prot].concat() {
            entry.1.insert(a);
        }
        if let Some(approved_name) = get_str(r, "approvedName") {
            entry.1.insert(approved_name);
        }
    }
    let mut genes: Vec<Value> = Vec::new();
    let (mut g_total, mut g_with_alias) = (0usize, 0usize);
    for (symbol, (id, raw)) in &gene_aliases {
        let aliases = clean_aliases(symbol, raw.iter().cloned().collect());
        g_total += aliases.len();
        if !aliases.is_empty() {
            g_with_alias += 1;
        }
        genes.push(json!({"id": id, "symbol": symbol, "aliases": aliases}));
    }
    println!(
        "target: {} rows ({} without an approved symbol) -> {} gene entries by symbol; \
         raw labels: {} symbolSynonyms (previous symbols) + {} synonyms + {} nameSynonyms \
         (protein names), plus approvedName; {} aliases kept after dedup, {} genes carry at least one",
        target_rows.len(),
        g_no_symbol,
        genes.len(),
        g_prev,
        g_syn,
        g_prot,
        g_total,
        g_with_alias
    );

    // ---- diseases: disease -------------------------------------------
    let disease_rows = read_rows(&pq("disease"))?;
    let mut diseases: Vec<Value> = Vec::new();
    let (mut x_exact, mut x_rel, mut x_nar, mut x_broad, mut x_with_alias) =
        (0usize, 0usize, 0usize, 0usize, 0usize);
    for r in &disease_rows {
        let (Some(id), Some(name)) = (get_str(r, "id"), get_str(r, "name")) else {
            continue;
        };
        let exact = get_str_list(r, "exactSynonyms");
        let rel = get_str_list(r, "relatedSynonyms");
        let nar = get_str_list(r, "narrowSynonyms");
        let broad = get_str_list(r, "broadSynonyms");
        x_exact += exact.len();
        x_rel += rel.len();
        x_nar += nar.len();
        x_broad += broad.len();
        let aliases = clean_aliases(&name, [exact, rel, nar, broad].concat());
        if !aliases.is_empty() {
            x_with_alias += 1;
        }
        diseases.push(json!({"id": id, "name": name, "aliases": aliases}));
    }
    let x_total: usize = diseases
        .iter()
        .map(|d| d["aliases"].as_array().map_or(0, Vec::len))
        .sum();
    println!(
        "disease: {} rows -> {} disease entries; raw lists: {} exactSynonyms + {} relatedSynonyms \
         + {} narrowSynonyms + {} broadSynonyms; {} aliases kept after dedup, {} diseases carry at least one",
        disease_rows.len(),
        diseases.len(),
        x_exact,
        x_rel,
        x_nar,
        x_broad,
        x_total,
        x_with_alias
    );

    // ---- write --------------------------------------------------------
    let mut root = Map::new();
    root.insert("drugs".to_string(), Value::Array(drugs));
    root.insert("genes".to_string(), Value::Array(genes));
    root.insert("diseases".to_string(), Value::Array(diseases));
    let out_path = data_dir.join("opentargets_aliases.json");
    std::fs::write(
        &out_path,
        serde_json::to_string_pretty(&Value::Object(root))?,
    )?;
    println!(
        "wrote {} ({} bytes)",
        out_path.display(),
        std::fs::metadata(&out_path)?.len()
    );
    Ok(())
}
