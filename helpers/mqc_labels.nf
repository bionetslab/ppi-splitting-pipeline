// Shared MultiQC display-label helpers (functions only, safe for every layer).
include { negsetNames; negsetSuffix } from '../functions/negsets'

// The MultiQC display label for one (dataset row, negative set): meta.mqc_labels[negset]
// if set, else "<id><negsetSuffix>". Report only; published paths key off meta.id.
def mqcLabel(meta, negset) {
    def mapped = (meta.mqc_labels instanceof Map) ? meta.mqc_labels[negset] : null
    // A GString never equals an equal String; these are compared and grouped on.
    return (mapped ?: "${meta.id}${negsetSuffix(meta, negset)}").toString()
}

// The label for an artefact of the whole row rather than one negative set: the
// first set's label, so it still sorts by params.mqc_order.
def mqcRowLabel(meta) {
    mqcLabel(meta, negsetNames(meta.negative_sampling_method)[0])
}
