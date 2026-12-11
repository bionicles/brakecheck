CREATE RANGE INDEX `claim_text_idx` FOR (n:`Claim`) ON (n.`text`);
CREATE RANGE INDEX `drug_name_idx` FOR (n:`Drug`) ON (n.`name`);
CREATE FULLTEXT INDEX `entity_names` FOR (n:`Gene`|`Drug`|`Disease`) ON EACH [n.`symbol`, n.`name`, n.`aliases`] OPTIONS {indexConfig: {`fulltext.analyzer`: 'standard-no-stop-words',`fulltext.eventually_consistent`: false}};
CREATE CONSTRAINT `disease_id_uniq` FOR (n:`Disease`) REQUIRE (n.`id`) IS UNIQUE;
CREATE CONSTRAINT `drug_id_uniq` FOR (n:`Drug`) REQUIRE (n.`id`) IS UNIQUE;
CREATE CONSTRAINT `gene_symbol_uniq` FOR (n:`Gene`) REQUIRE (n.`symbol`) IS UNIQUE;
CREATE CONSTRAINT `paper_pmid_uniq` FOR (n:`Paper`) REQUIRE (n.`pmid`) IS UNIQUE;
CREATE CONSTRAINT `tissue_name_uniq` FOR (n:`Tissue`) REQUIRE (n.`name`) IS UNIQUE;
