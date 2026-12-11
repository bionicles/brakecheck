//! Convert the Open Targets Platform bulk release (Parquet, EBI
//! file service, release 26.12) into the filed JSON formats the
//! BrakeCheck loader already speaks:
//!
//!   data/opentargets_mechanisms_full.json — ChEMBL id -> drug entry,
//!     the exact `MechanismsFile` shape of opentargets.rs.
//!   data/opentargets_diseases_full.json — disease id -> disease
//!     pull, the exact shape of the filed opentargets_diseases.json
//!     (rows restricted to drugs that are in the mechanism layer).
//!   data/opentargets_drug_warnings.json — sidecar: ChEMBL id ->
//!     the drug's warnings from the release's drug_warning dataset,
//!     fields as the dataset expresses them. Not part of the
//!     mechanisms format; nothing in the loader reads it yet.
//!   data/opentargets_tissue_expression.json — sidecar: gene
//!     symbol -> tissues where the gene is expressed, from the
//!     release's baseline_expression dataset. "Expressed" = the
//!     dataset's median value >= 1.0 over its bulk RNA-seq rows
//!     whose unit is TPM (the GTEx and DICE sources; the protein
//!     and single-cell CPM rows are not TPM and are excluded).
//!     Keys are exactly the gene symbols of the OmniPath network,
//!     with an empty list where no tissue qualifies.
//!
//! Inputs (under data/opentargets-full/): drug_mechanism_of_action,
//! drug_molecule, disease, clinical_indication, target (the target
//! dataset supplies the Ensembl id -> approved symbol mapping).
//!
//! Scope: the drug layer is every molecule that appears in
//! drug_mechanism_of_action. USED_FOR pairs are the APPROVAL-stage
//! rows of clinical_indication for those drugs. Prints a full
//! accounting, including every dropped row and why.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs::File;
use std::path::PathBuf;

use arrow::array::{Array, Float64Array, LargeStringArray};
use arrow::record_batch::RecordBatch;
use brakecheck::opentargets::{DrugMechanisms, MoaRow, MoaRows, Target};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::arrow::ProjectionMask;
use parquet::file::reader::{FileReader, SerializedFileReader};
use parquet::record::{Field, Row};
use serde_json::{json, Map, Value};

fn batch_str<'a>(batch: &'a RecordBatch, name: &str) -> Option<&'a LargeStringArray> {
    batch
        .column_by_name(name)
        .and_then(|c| c.as_any().downcast_ref::<LargeStringArray>())
}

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

fn read_rows(path: &PathBuf) -> Result<Vec<Row>, BoxErr> {
    let reader = SerializedFileReader::new(File::open(path)?)?;
    let iter = reader.get_row_iter(None)?;
    let mut rows = Vec::new();
    for r in iter {
        rows.push(r?);
    }
    Ok(rows)
}

fn data_dir() -> PathBuf {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let repo = root.join("../../data");
    if repo.join("opentargets-full").exists() || repo.join("edges.json").exists() {
        repo
    } else {
        root.join("../../../data")
    }
}

fn main() -> Result<(), BoxErr> {
    let data_dir = data_dir();
    let ot_dir = data_dir.join("opentargets-full");
    let pq = |name: &str| ot_dir.join(name).join("00000000.parquet");

    // ---- target: Ensembl id -> approved symbol --------------------
    let target_rows = read_rows(&pq("target"))?;
    let mut symbol_of: HashMap<String, String> = HashMap::new();
    let mut target_no_symbol = 0usize;
    for r in &target_rows {
        let (Some(id), sym) = (get_str(r, "id"), get_str(r, "approvedSymbol")) else {
            continue;
        };
        match sym {
            Some(s) if !s.is_empty() => {
                symbol_of.insert(id, s);
            }
            _ => target_no_symbol += 1,
        }
    }
    println!(
        "target: {} rows, {} ensembl->symbol mappings, {} rows without an approved symbol",
        target_rows.len(),
        symbol_of.len(),
        target_no_symbol
    );

    // ---- drug_molecule: ChEMBL id -> name --------------------------
    let mol_rows = read_rows(&pq("drug_molecule"))?;
    let mut name_of: HashMap<String, String> = HashMap::new();
    for r in &mol_rows {
        if let (Some(id), Some(name)) = (get_str(r, "id"), get_str(r, "name")) {
            name_of.insert(id, name);
        }
    }
    println!(
        "drug_molecule: {} rows, {} with a name",
        mol_rows.len(),
        name_of.len()
    );

    // ---- drug_mechanism_of_action ----------------------------------
    let moa_rows = read_rows(&pq("drug_mechanism_of_action"))?;
    println!("drug_mechanism_of_action: {} rows", moa_rows.len());

    let mut type_tally: BTreeMap<String, usize> = BTreeMap::new();
    let mut rows_no_chembl = 0usize;
    let mut expansions = 0usize;
    let mut expansions_no_targets = 0usize;
    let mut target_hits = 0usize;
    let mut target_absent = 0usize; // ensembl id not in the target dataset at all
    let mut unmappable_ids: BTreeSet<String> = BTreeSet::new();
    let mut null_mechanism = 0usize;
    let mut null_action = 0usize;
    // chembl id -> set of (mechanism, action, targets-json) for dedup
    let mut per_drug: BTreeMap<String, BTreeSet<(String, String, String)>> = BTreeMap::new();

    for r in &moa_rows {
        let chembl_ids = get_str_list(r, "chemblIds");
        if chembl_ids.is_empty() {
            rows_no_chembl += 1;
            continue;
        }
        let mechanism = get_str(r, "mechanismOfAction").unwrap_or_else(|| {
            null_mechanism += 1;
            String::new()
        });
        let action = get_str(r, "actionType").unwrap_or_else(|| {
            null_action += 1;
            String::new()
        });
        if let Some(t) = get_str(r, "targetType") {
            *type_tally.entry(t).or_default() += 1;
        }
        let target_ids = get_str_list(r, "targets");
        for chembl in &chembl_ids {
            expansions += 1;
            if target_ids.is_empty() {
                expansions_no_targets += 1;
                continue;
            }
            let mut targets: Vec<Target> = Vec::new();
            for tid in &target_ids {
                match symbol_of.get(tid) {
                    Some(sym) => {
                        target_hits += 1;
                        let t = Target {
                            approved_symbol: sym.clone(),
                            id: tid.clone(),
                        };
                        if !targets.iter().any(|x| x.id == t.id) {
                            targets.push(t);
                        }
                    }
                    None => {
                        // distinguish: id unknown to the target
                        // dataset vs known but symbol-less. Symbol-less
                        // ids were counted at map build; recheck by
                        // scanning is too costly, so track absence from
                        // the map and report the symbol-less pool size
                        // separately (printed above).
                        target_absent += 1;
                        unmappable_ids.insert(tid.clone());
                    }
                }
            }
            if targets.is_empty() {
                continue; // whole row unmappable for this drug
            }
            targets.sort_by(|a, b| a.id.cmp(&b.id));
            let key = serde_json::to_string(&targets)?;
            per_drug.entry(chembl.clone()).or_default().insert((
                mechanism.clone(),
                action.clone(),
                key,
            ));
        }
    }
    // symbol-less-but-present ids cannot be separated from absent ids
    // in the tally above without a second set; rebuild the present set
    // cheaply from the target rows for an exact split.
    let present_ids: HashSet<&str> = target_rows
        .iter()
        .filter_map(|r| get_str(r, "id"))
        .map(|s| Box::leak(s.into_boxed_str()) as &str)
        .collect();
    let absent_exact = unmappable_ids
        .iter()
        .filter(|id| !present_ids.contains(id.as_str()))
        .count();
    let target_nosym = unmappable_ids.len() - absent_exact;
    println!(
        "mechanism expansion: {} row x drug expansions; {} dropped (no targets listed); \
         {} target references mapped, {} unmappable occurrences ({} distinct ids: {} absent from \
         the target dataset, {} present but without an approved symbol)",
        expansions,
        expansions_no_targets,
        target_hits,
        target_absent,
        unmappable_ids.len(),
        absent_exact,
        target_nosym
    );
    println!(
        "null mechanismOfAction rows: {}, null actionType rows: {}, rows with no chemblIds: {}",
        null_mechanism, null_action, rows_no_chembl
    );
    println!("targetType tally: {:?}", type_tally);

    // ---- assemble the mechanisms file -------------------------------
    let mut mechs: BTreeMap<String, DrugMechanisms> = BTreeMap::new();
    let mut drugs_missing_name = 0usize;
    let mut total_moa_rows = 0usize;
    let mut total_targets_edges = 0usize;
    let mut layer_symbols: BTreeSet<String> = BTreeSet::new();
    for (chembl, rowset) in &per_drug {
        let name = match name_of.get(chembl) {
            Some(n) => n.clone(),
            None => {
                drugs_missing_name += 1;
                chembl.clone()
            }
        };
        let mut rows: Vec<MoaRow> = Vec::new();
        for (mechanism, action, targets_json) in rowset {
            let targets: Vec<Target> = serde_json::from_str(targets_json)?;
            total_targets_edges += targets.len();
            for t in &targets {
                layer_symbols.insert(t.approved_symbol.clone());
            }
            rows.push(MoaRow {
                mechanism_of_action: mechanism.clone(),
                action_type: action.clone(),
                targets,
            });
        }
        total_moa_rows += rows.len();
        mechs.insert(
            chembl.clone(),
            DrugMechanisms {
                id: chembl.clone(),
                name,
                mechanisms_of_action: MoaRows { rows },
            },
        );
    }
    println!(
        "drug layer: {} drugs, {} mechanism rows after dedup, {} TARGETS edges, \
         {} distinct target symbols; {} drugs had no name in drug_molecule (id used as name)",
        mechs.len(),
        total_moa_rows,
        total_targets_edges,
        layer_symbols.len(),
        drugs_missing_name
    );

    let mechs_path = data_dir.join("opentargets_mechanisms_full.json");
    std::fs::write(&mechs_path, serde_json::to_string_pretty(&mechs)?)?;
    println!("wrote {}", mechs_path.display());

    // prove the filed parser accepts the full file unchanged
    let parsed = brakecheck::opentargets::load_mechanisms(&mechs_path)?;
    println!(
        "parser check: load_mechanisms reads back {} drugs",
        parsed.len()
    );
    for demo in [
        "CHEMBL2108675",
        "CHEMBL939",
        "CHEMBL553",
        "CHEMBL3353410",
        "CHEMBL1173655",
        "CHEMBL4558324",
        "CHEMBL4650319",
    ] {
        match parsed.get(demo) {
            Some(d) => println!(
                "  demo drug {} ({}) present: {} rows",
                demo,
                d.name,
                d.mechanisms_of_action.rows.len()
            ),
            None => println!("  demo drug {} MISSING", demo),
        }
    }

    // ---- disease names ----------------------------------------------
    let disease_rows = read_rows(&pq("disease"))?;
    let mut disease_name: HashMap<String, String> = HashMap::new();
    for r in &disease_rows {
        if let (Some(id), Some(name)) = (get_str(r, "id"), get_str(r, "name")) {
            disease_name.insert(id, name);
        }
    }
    println!(
        "disease: {} rows, {} with a name",
        disease_rows.len(),
        disease_name.len()
    );

    // ---- clinical_indication -> diseases file + USED_FOR pairs ------
    let ind_rows = read_rows(&pq("clinical_indication"))?;
    println!("clinical_indication: {} rows", ind_rows.len());
    let mut ind_for_layer = 0usize;
    let mut approved_pairs: BTreeSet<(String, String)> = BTreeSet::new();
    let mut by_disease: BTreeMap<String, Vec<(String, String)>> = BTreeMap::new(); // disease -> [(stage, drug)]
    for r in &ind_rows {
        let (Some(drug), Some(disease), Some(stage)) = (
            get_str(r, "drugId"),
            get_str(r, "diseaseId"),
            get_str(r, "maxClinicalStage"),
        ) else {
            continue;
        };
        if !mechs.contains_key(&drug) {
            continue;
        }
        ind_for_layer += 1;
        if stage == "APPROVAL" {
            approved_pairs.insert((drug.clone(), disease.clone()));
        }
        by_disease.entry(disease).or_default().push((stage, drug));
    }
    let approved_diseases: BTreeSet<&str> =
        approved_pairs.iter().map(|(_, d)| d.as_str()).collect();
    println!(
        "indications for layer drugs: {} rows; distinct APPROVAL (drug, disease) pairs: {} \
         over {} diseases; diseases with any layer-drug indication: {}",
        ind_for_layer,
        approved_pairs.len(),
        approved_diseases.len(),
        by_disease.len()
    );

    let mut diseases_file: Map<String, Value> = Map::new();
    for (disease, mut rows) in by_disease {
        rows.sort();
        rows.dedup();
        let row_json: Vec<Value> = rows
            .iter()
            .map(|(stage, drug)| {
                json!({
                    "maxClinicalStage": stage,
                    "drug": {"id": drug, "name": name_of.get(drug).cloned().unwrap_or_else(|| drug.clone())},
                })
            })
            .collect();
        diseases_file.insert(
            disease.clone(),
            json!({
                "name": disease_name.get(&disease).cloned().unwrap_or_else(|| disease.clone()),
                "count": row_json.len(),
                "rows": row_json,
            }),
        );
    }
    let diseases_path = data_dir.join("opentargets_diseases_full.json");
    std::fs::write(
        &diseases_path,
        serde_json::to_string_pretty(&Value::Object(diseases_file))?,
    )?;
    println!("wrote {}", diseases_path.display());

    // ---- target symbols vs the OmniPath gene set ---------------------
    let edges_text = std::fs::read_to_string(data_dir.join("edges.json"))?;
    let edges_json: Value = serde_json::from_str(&edges_text)?;
    let mut net_genes: HashSet<String> = HashSet::new();
    if let Some(edges) = edges_json.get("edges").and_then(|e| e.as_array()) {
        for e in edges {
            for k in ["source", "target"] {
                if let Some(s) = e.get(k).and_then(|v| v.as_str()) {
                    net_genes.insert(s.to_string());
                }
            }
        }
    }
    let not_in_net: Vec<&String> = layer_symbols
        .iter()
        .filter(|s| !net_genes.contains(*s))
        .collect();
    println!(
        "network check: {} target symbols, {} already genes in the OmniPath network, \
         {} not in the network (add_drugs would create bare Gene nodes for those)",
        layer_symbols.len(),
        layer_symbols.len() - not_in_net.len(),
        not_in_net.len()
    );

    println!(
        "WOULD-BE STORE COUNTS (if add_drugs consumed these files in full): \
         Drug {}, Disease {} (with >=1 approved pair), TARGETS {}, USED_FOR {}",
        mechs.len(),
        approved_diseases.len(),
        total_targets_edges,
        approved_pairs.len()
    );

    // ---- baseline_expression -> tissue sidecar -----------------------
    {
        let mut tissues_of: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
        for g in &net_genes {
            tissues_of.entry(g.clone()).or_default();
        }
        let mut scanned = 0usize;
        let mut passed = 0usize;
        let mut passed_by_source: BTreeMap<String, usize> = BTreeMap::new();
        let mut tissues_seen: BTreeSet<String> = BTreeSet::new();
        for part in 0..10 {
            let path = ot_dir
                .join("baseline_expression")
                .join(format!("{part:08}.parquet"));
            let builder = ParquetRecordBatchReaderBuilder::try_new(File::open(&path)?)?;
            let mask = ProjectionMask::columns(
                builder.parquet_schema(),
                vec![
                    "targetId",
                    "tissueBiosampleFromSource",
                    "datatypeId",
                    "unit",
                    "median",
                    "datasourceId",
                ],
            );
            let reader = builder
                .with_projection(mask)
                .with_batch_size(65_536)
                .build()?;
            for batch in reader {
                let batch = batch?;
                let tg = batch_str(&batch, "targetId").expect("targetId column");
                let ti = batch_str(&batch, "tissueBiosampleFromSource").expect("tissue column");
                let dt = batch_str(&batch, "datatypeId").expect("datatypeId column");
                let un = batch_str(&batch, "unit").expect("unit column");
                let ds = batch_str(&batch, "datasourceId").expect("datasourceId column");
                let med = batch
                    .column_by_name("median")
                    .and_then(|c| c.as_any().downcast_ref::<Float64Array>())
                    .expect("median column");
                for i in 0..batch.num_rows() {
                    scanned += 1;
                    if dt.is_null(i) || dt.value(i) != "bulk rna-seq" {
                        continue;
                    }
                    if un.is_null(i) || un.value(i) != "TPM" {
                        continue;
                    }
                    if med.is_null(i) || med.value(i) < 1.0 {
                        continue;
                    }
                    if tg.is_null(i) || ti.is_null(i) || ti.value(i).is_empty() {
                        continue;
                    }
                    let Some(sym) = symbol_of.get(tg.value(i)) else {
                        continue;
                    };
                    let Some(set) = tissues_of.get_mut(sym) else {
                        continue; // not a network gene
                    };
                    set.insert(ti.value(i).to_string());
                    tissues_seen.insert(ti.value(i).to_string());
                    passed += 1;
                    if !ds.is_null(i) {
                        *passed_by_source.entry(ds.value(i).to_string()).or_default() += 1;
                    }
                }
            }
        }
        let covered = tissues_of.values().filter(|s| !s.is_empty()).count();
        let out: BTreeMap<String, Vec<String>> = tissues_of
            .into_iter()
            .map(|(k, v)| (k, v.into_iter().collect()))
            .collect();
        let expr_path = data_dir.join("opentargets_tissue_expression.json");
        std::fs::write(&expr_path, serde_json::to_string_pretty(&out)?)?;
        let size = std::fs::metadata(&expr_path)?.len();
        println!(
            "baseline_expression: {} rows scanned across 10 parts; {} bulk RNA-seq TPM rows \
             with median >= 1 landed on network genes (by source {:?}); {} distinct tissues; \
             tissue sidecar covers {} of {} network genes; wrote {} ({} bytes)",
            scanned,
            passed,
            passed_by_source,
            tissues_seen.len(),
            covered,
            net_genes.len(),
            expr_path.display(),
            size
        );
    }

    // ---- drug_warning -> sidecar ------------------------------------
    let warn_rows = read_rows(&pq("drug_warning"))?;
    let mut warn_rows_no_chembl = 0usize;
    let mut warnings_by_drug: BTreeMap<String, Vec<Value>> = BTreeMap::new();
    let mut warning_type_tally: BTreeMap<String, usize> = BTreeMap::new();
    for r in &warn_rows {
        let chembl_ids = get_str_list(r, "chemblIds");
        if chembl_ids.is_empty() {
            warn_rows_no_chembl += 1;
            continue;
        }
        let mut w = Map::new();
        let mut put = |k: &str, v: Option<Value>| {
            if let Some(v) = v {
                w.insert(k.to_string(), v);
            }
        };
        put("warningType", get_str(r, "warningType").map(Value::from));
        put("description", get_str(r, "description").map(Value::from));
        put(
            "toxicityClass",
            get_str(r, "toxicityClass").map(Value::from),
        );
        put("country", get_str(r, "country").map(Value::from));
        put("efoTerm", get_str(r, "efoTerm").map(Value::from));
        put("efoId", get_str(r, "efoId").map(Value::from));
        if let Some(Field::Int(y)) = col(r, "year") {
            w.insert("year".to_string(), json!(y));
        }
        if let Some(Field::ListInternal(items)) = col(r, "references") {
            let refs: Vec<Value> = items
                .elements()
                .iter()
                .filter_map(|f| match f {
                    Field::Group(g) => {
                        let mut m = Map::new();
                        for k in ["id", "source", "url"] {
                            if let Some(s) = get_str(g, k) {
                                m.insert(k.to_string(), Value::from(s));
                            }
                        }
                        Some(Value::Object(m))
                    }
                    _ => None,
                })
                .collect();
            if !refs.is_empty() {
                w.insert("references".to_string(), Value::Array(refs));
            }
        }
        if let Some(t) = w.get("warningType").and_then(|v| v.as_str()) {
            *warning_type_tally.entry(t.to_string()).or_default() += 1;
        }
        let wv = Value::Object(w);
        for chembl in &chembl_ids {
            warnings_by_drug
                .entry(chembl.clone())
                .or_default()
                .push(wv.clone());
        }
    }
    let mut blackbox_drugs = 0usize;
    let mut warned_in_layer = 0usize;
    let mut blackbox_in_layer = 0usize;
    for (chembl, ws) in warnings_by_drug.iter_mut() {
        ws.sort_by_key(|a| a.to_string());
        ws.dedup();
        let has_bb = ws
            .iter()
            .any(|w| w.get("warningType").and_then(|v| v.as_str()) == Some("Black Box Warning"));
        if has_bb {
            blackbox_drugs += 1;
        }
        if mechs.contains_key(chembl) {
            warned_in_layer += 1;
            if has_bb {
                blackbox_in_layer += 1;
            }
        }
    }
    let total_warning_entries: usize = warnings_by_drug.values().map(|v| v.len()).sum();
    println!(
        "drug_warning: {} rows ({} with no chemblIds), warningType tally {:?}; \
         sidecar covers {} drugs with {} warning entries after dedup; \
         {} drugs carry a Black Box Warning; in the mechanism layer: {} warned drugs, \
         {} of them black-box",
        warn_rows.len(),
        warn_rows_no_chembl,
        warning_type_tally,
        warnings_by_drug.len(),
        total_warning_entries,
        blackbox_drugs,
        warned_in_layer,
        blackbox_in_layer
    );
    let warnings_path = data_dir.join("opentargets_drug_warnings.json");
    std::fs::write(
        &warnings_path,
        serde_json::to_string_pretty(&warnings_by_drug)?,
    )?;
    println!("wrote {}", warnings_path.display());
    Ok(())
}
