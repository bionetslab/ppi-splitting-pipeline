// The negative sets a row asks for: its comma-separated negative_sampling_method, in order.
def negsetNames(method) {
    method.toString().tokenize(',')*.trim().findAll { n -> n }
}

// "_<negset>" on file names, MultiQC labels and output folders, only when the row has several sets,
// so single-set runs keep their old names.
def negsetSuffix(meta, negset) {
    negsetNames(meta.negative_sampling_method).size() > 1 ? "_${negset}" : ""
}
