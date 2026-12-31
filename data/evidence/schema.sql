PRAGMA foreign_keys = ON;

-- ============================================================================
-- 1. REFERENCE AND CLASSIFICATION TABLES (LOOKUP TABLES)
-- ============================================================================

CREATE TABLE modules (
    code        TEXT PRIMARY KEY CHECK (code IN (
        'virus', 'signaling', 'tnf_nfkb', 'caspase_switch',
        'necroptosis', 'apoptosis', 'pyroptosis', 'stress',
        'epithelium', 'macrophage', 'nk', 'neutrophil',
        'mechanics', 'extracellular'
    )),
    title       TEXT NOT NULL CHECK (TRIM(title) != ''),
    description TEXT NOT NULL CHECK (TRIM(description) != '')
);

CREATE TABLE target_types (
    code        TEXT PRIMARY KEY CHECK (code IN ('parameter', 'observable')),
    description TEXT NOT NULL CHECK (TRIM(description) != '')
);

CREATE TABLE value_sources (
    code        TEXT PRIMARY KEY CHECK (code IN ('direct', 'derived', 'calibrated')),
    description TEXT NOT NULL CHECK (TRIM(description) != '')
);

CREATE TABLE roles (
    code        TEXT PRIMARY KEY CHECK (code IN (
        'direct_parameterization',
        'indirect_parameterization',
        'calibration_constraint',
        'validation'
    )),
    description TEXT NOT NULL CHECK (TRIM(description) != '')
);

CREATE TABLE data_types (
    code        TEXT PRIMARY KEY CHECK (code IN (
        'point',
        'interval',
        'upper_bound',
        'lower_bound',
        'dataset',
        'qualitative'
    )),
    description TEXT NOT NULL CHECK (TRIM(description) != '')
);

CREATE TABLE value_origins (
    code        TEXT PRIMARY KEY CHECK (code IN (
        'direct_measurement',
        'derived_from_measurement',
        'literature_model_fit'
    )),
    description TEXT NOT NULL CHECK (TRIM(description) != '')
);

CREATE TABLE spread_types (
    code        TEXT PRIMARY KEY CHECK (code IN ('sd', 'sem', 'ci95', 'iqr', 'min_max')),
    description TEXT NOT NULL CHECK (TRIM(description) != '')
);

CREATE TABLE series_types (
    code        TEXT PRIMARY KEY CHECK (code IN ('time_series', 'dose_response', 'distribution')),
    description TEXT NOT NULL CHECK (TRIM(description) != '')
);

CREATE TABLE units (
    unit        TEXT PRIMARY KEY CHECK (TRIM(unit) != ''),
    dimension   TEXT NOT NULL CHECK (TRIM(dimension) != ''),
    description TEXT NOT NULL CHECK (TRIM(description) != '')
);

CREATE TABLE biological_systems (
    system_id    TEXT PRIMARY KEY CHECK (TRIM(system_id) != ''),
    name         TEXT NOT NULL CHECK (TRIM(name) != ''),
    organism     TEXT NOT NULL CHECK (TRIM(organism) != ''),
    system_class TEXT NOT NULL CHECK (system_class IN (
        'primary_ali',
        'primary_cells',
        'ex_vivo_tissue',
        'in_vivo',
        'clinical',
        'cell_line',
        'recombinant_in_vitro',
        'theoretical'
    )),
    tissue       TEXT CHECK (tissue IS NULL OR TRIM(tissue) != '')
);

CREATE TABLE assays (
    assay_id    TEXT PRIMARY KEY CHECK (TRIM(assay_id) != ''),
    category    TEXT NOT NULL CHECK (TRIM(category) != ''),
    description TEXT NOT NULL CHECK (TRIM(description) != '')
);

-- ============================================================================
-- 2. PRIMARY CURATED DATA TABLES
-- ============================================================================

CREATE TABLE sources (
    citekey TEXT PRIMARY KEY CHECK (TRIM(citekey) != ''),
    authors TEXT NOT NULL CHECK (TRIM(authors) != ''),
    year    INTEGER NOT NULL,
    title   TEXT NOT NULL CHECK (TRIM(title) != ''),
    journal TEXT CHECK (journal IS NULL OR TRIM(journal) != ''),
    doi     TEXT UNIQUE CHECK (doi IS NULL OR TRIM(doi) != ''),
    pmid    TEXT UNIQUE CHECK (pmid IS NULL OR TRIM(pmid) != ''),
    CHECK (doi IS NOT NULL OR pmid IS NOT NULL)
);

CREATE TABLE model_targets (
    target_id    TEXT PRIMARY KEY CHECK (TRIM(target_id) != ''),
    target_type  TEXT NOT NULL REFERENCES target_types(code),
    module       TEXT NOT NULL REFERENCES modules(code),
    latex_symbol TEXT CHECK (latex_symbol IS NULL OR TRIM(latex_symbol) != ''),
    name         TEXT NOT NULL CHECK (TRIM(name) != ''),
    description  TEXT NOT NULL CHECK (TRIM(description) != ''),
    unit         TEXT REFERENCES units(unit),
    model_value  REAL,
    value_source TEXT REFERENCES value_sources(code),
    expression   TEXT CHECK (expression IS NULL OR TRIM(expression) != ''),
    notes        TEXT CHECK (notes IS NULL OR TRIM(notes) != ''),

    CHECK (
        (target_type = 'observable' AND model_value IS NULL AND value_source IS NULL AND expression IS NULL)
        OR
        (target_type = 'parameter'  AND latex_symbol IS NOT NULL AND unit IS NOT NULL AND value_source IS NOT NULL)
    ),
    CHECK (
        (value_source = 'derived'    AND expression IS NOT NULL)
        OR
        (value_source = 'calibrated' AND expression IS NULL)
        OR
        (value_source = 'direct')
        OR
        (value_source IS NULL)
    )
);

CREATE TABLE datasets (
    dataset_id    TEXT PRIMARY KEY CHECK (TRIM(dataset_id) != ''),
    series_type   TEXT NOT NULL REFERENCES series_types(code),
    x_name        TEXT NOT NULL CHECK (TRIM(x_name) != ''),
    x_unit        TEXT REFERENCES units(unit),
    y_name        TEXT NOT NULL CHECK (TRIM(y_name) != ''),
    y_unit        TEXT NOT NULL REFERENCES units(unit),
    normalization TEXT CHECK (normalization IS NULL OR TRIM(normalization) != '')
);

CREATE TABLE dataset_points (
    dataset_id   TEXT NOT NULL REFERENCES datasets(dataset_id) ON UPDATE CASCADE ON DELETE CASCADE,
    point_index  INTEGER NOT NULL CHECK (point_index >= 1),
    series_label TEXT CHECK (series_label IS NULL OR TRIM(series_label) != ''),
    replicate    INTEGER CHECK (replicate IS NULL OR replicate >= 1),
    x_value      REAL,
    x_label      TEXT CHECK (x_label IS NULL OR TRIM(x_label) != ''),
    y_value      REAL,
    y_lower      REAL,
    y_upper      REAL,
    spread_type  TEXT REFERENCES spread_types(code),
    n_samples    INTEGER CHECK (n_samples IS NULL OR n_samples >= 1),
    notes        TEXT CHECK (notes IS NULL OR TRIM(notes) != ''),
    PRIMARY KEY (dataset_id, point_index),
    CHECK (x_value IS NOT NULL OR x_label IS NOT NULL),
    CHECK (y_value IS NOT NULL OR (y_lower IS NOT NULL AND y_upper IS NOT NULL) OR notes IS NOT NULL),
    CHECK (
        (y_lower IS NULL AND y_upper IS NULL AND spread_type IS NULL)
        OR
        (y_lower IS NOT NULL AND y_upper IS NOT NULL AND spread_type IS NOT NULL AND y_lower <= y_upper
         AND (y_value IS NULL OR (y_lower <= y_value AND y_value <= y_upper)))
    )
);

CREATE TABLE evidence (
    evidence_id     TEXT PRIMARY KEY CHECK (TRIM(evidence_id) != ''),
    source_citekey  TEXT NOT NULL REFERENCES sources(citekey),
    statement       TEXT NOT NULL CHECK (TRIM(statement) != ''),

    data_type       TEXT NOT NULL REFERENCES data_types(code),
    value_origin    TEXT REFERENCES value_origins(code),

    value           REAL,
    lower           REAL,
    upper           REAL,
    spread_type     TEXT REFERENCES spread_types(code),
    unit            TEXT REFERENCES units(unit),
    dataset_id      TEXT REFERENCES datasets(dataset_id),

    system_id       TEXT NOT NULL REFERENCES biological_systems(system_id),
    assay_id        TEXT REFERENCES assays(assay_id),
    conditions      TEXT CHECK (conditions IS NULL OR TRIM(conditions) != ''),
    source_location TEXT CHECK (source_location IS NULL OR TRIM(source_location) != ''),
    conversion      TEXT CHECK (conversion IS NULL OR TRIM(conversion) != ''),
    notes           TEXT CHECK (notes IS NULL OR TRIM(notes) != ''),

    CHECK (
        (data_type = 'point' AND value IS NOT NULL AND unit IS NOT NULL AND (
            (lower IS NULL AND upper IS NULL AND spread_type IS NULL) OR
            (lower IS NOT NULL AND upper IS NOT NULL AND spread_type IS NOT NULL AND lower <= value AND value <= upper)
        )) OR
        (data_type = 'interval'     AND value IS NULL AND lower IS NOT NULL AND upper IS NOT NULL AND spread_type IS NULL AND unit IS NOT NULL AND lower < upper) OR
        (data_type = 'upper_bound'  AND value IS NULL AND lower IS NULL     AND upper IS NOT NULL AND spread_type IS NULL AND unit IS NOT NULL) OR
        (data_type = 'lower_bound'  AND value IS NULL AND lower IS NOT NULL AND upper IS NULL     AND spread_type IS NULL AND unit IS NOT NULL) OR
        (data_type = 'dataset'      AND value IS NULL AND lower IS NULL     AND upper IS NULL     AND spread_type IS NULL AND unit IS NULL     AND dataset_id IS NOT NULL) OR
        (data_type = 'qualitative'  AND value IS NULL AND lower IS NULL     AND upper IS NULL     AND spread_type IS NULL AND unit IS NULL     AND dataset_id IS NULL)
    ),
    CHECK (
        (data_type = 'qualitative' AND value_origin IS NULL AND conversion IS NULL) OR
        (data_type != 'qualitative' AND value_origin = 'direct_measurement'       AND conversion IS NULL) OR
        (data_type != 'qualitative' AND value_origin = 'derived_from_measurement' AND conversion IS NOT NULL) OR
        (data_type != 'qualitative' AND value_origin = 'literature_model_fit')
    )
);

CREATE TABLE target_evidence (
    target_id   TEXT NOT NULL REFERENCES model_targets(target_id) ON UPDATE CASCADE,
    evidence_id TEXT NOT NULL REFERENCES evidence(evidence_id)    ON UPDATE CASCADE,
    role        TEXT NOT NULL REFERENCES roles(code),
    PRIMARY KEY (target_id, evidence_id)
);

CREATE INDEX idx_model_targets_module      ON model_targets(module);
CREATE INDEX idx_model_targets_type        ON model_targets(target_type);
CREATE INDEX idx_evidence_source           ON evidence(source_citekey);
CREATE INDEX idx_evidence_dataset          ON evidence(dataset_id);
CREATE INDEX idx_evidence_system           ON evidence(system_id);
CREATE INDEX idx_target_evidence_evidence  ON target_evidence(evidence_id);
CREATE INDEX idx_target_evidence_role      ON target_evidence(role);

CREATE VIEW v_target_evidence AS
SELECT
    mt.module,
    mt.target_type,
    mt.target_id,
    mt.latex_symbol,
    mt.model_value,
    mt.unit AS target_unit,
    mt.value_source,
    mt.expression,
    te.role,
    ev.evidence_id,
    ev.source_citekey,
    ev.statement,
    ev.data_type,
    ev.value_origin,
    ev.value,
    ev.lower,
    ev.upper,
    ev.spread_type,
    ev.unit AS evidence_unit,
    ev.dataset_id,
    ev.system_id,
    bs.organism,
    bs.system_class,
    ev.assay_id,
    ev.conditions,
    ev.source_location,
    ev.conversion,
    ev.notes
FROM target_evidence te
JOIN model_targets mt      ON mt.target_id = te.target_id
JOIN evidence ev           ON ev.evidence_id = te.evidence_id
JOIN biological_systems bs ON bs.system_id = ev.system_id;
