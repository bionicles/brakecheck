CREATE RANGE INDEX `claim_text_idx` FOR (n:`Claim`) ON (n.`text`);
CREATE RANGE INDEX `disease_id_idx` FOR (n:`Disease`) ON (n.`id`);
CREATE RANGE INDEX `drug_id_idx` FOR (n:`Drug`) ON (n.`id`);
CREATE RANGE INDEX `drug_name_idx` FOR (n:`Drug`) ON (n.`name`);
CREATE RANGE INDEX `gene_symbol_idx` FOR (n:`Gene`) ON (n.`symbol`);
CREATE RANGE INDEX `paper_pmid_idx` FOR (n:`Paper`) ON (n.`pmid`);
