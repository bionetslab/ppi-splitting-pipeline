// Resolve params.gurobi_license to a file, or [] when there is none to stage.
// Unset/blank -> [] (Gurobi uses its own lookup); a missing path -> error.
def gurobiLicenseFile(value) {
    if (!value || value instanceof Boolean || value.toString() == "true") {
        return []
    }
    return file(value.toString(), checkIfExists: true)
}
