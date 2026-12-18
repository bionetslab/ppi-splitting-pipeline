process FETCH_DATA {
    publishDir(path: { "${params.outdir}/${meta.id}/data" }, mode: 'copy')
    tag "${meta.id}"

    input:
    tuple val(meta), path(proteins)  // plain text file, one protein ID per line

    output:
    tuple val(meta), path("sequences.fasta"),    emit: sequences
    tuple val(meta), path("go_annotations.tsv"), emit: go_annotations
    tuple val(meta), path("species.tsv"),        emit: species

    script:
    """
    fetch_data.py ${proteins} sequences.fasta go_annotations.tsv species.tsv \\
        --exclude-evidence "${params.go_exclude_evidence}"
    """
}

def shellQuote(arg) {
    return "'" + arg.toString().replace("'", "'\\''") + "'"
}

// DDI mode's FETCH_DATA: turns Pfam family accessions into sampled domain
// instances and their sequences and species, from bulk Pfam/UniProt data.
process FETCH_DOMAIN_META {
    publishDir(path: { "${params.outdir}/${meta.id}/data" }, mode: 'copy')
    tag "${meta.id}"
    // A mid-stream truncation of the Pfam download kills the task; retry it.
    label 'error_retry'

    input:
    tuple val(meta), path(families)  // plain text, one Pfam family accession per line
    path clans                       // Pfam-A.clans.tsv(.gz), or [] to download it
    path pfam_regions                // local Pfam-A.regions.tsv.gz, or [] to stream it from EBI
    path uniprot_dats                // UniProt flat file(s), Swiss-Prot first, or [] to download Swiss-Prot

    output:
    tuple val(meta), path("sequences.fasta"),        emit: sequences
    tuple val(meta), path("species.tsv"),            emit: species
    tuple val(meta), path("instances.tsv"),          emit: instances
    tuple val(meta), path("cooccurrence.tsv"),       emit: cooccurrence
    // Always written, header-only when nothing was dropped.
    tuple val(meta), path("dropped_families.tsv"),   emit: dropped_families

    script:
    def clans_arg   = clans      ? "--clans ${shellQuote(clans)}"           : ''
    def regions_arg = pfam_regions ? "--pfam-regions ${shellQuote(pfam_regions)}" : ''
    def dat_arg = uniprot_dats ? "--uniprot-dat ${uniprot_dats}" : ''
    // params.instance_tiers may be a List (config) or a comma-separated String (CLI).
    def tiers       = params.instance_tiers instanceof List ? params.instance_tiers.join(',') : params.instance_tiers
    """
    fetch_domains.py \\
        --families  ${families} \\
        --examples-target ${params.ddi_examples_target} \\
        --pool-factor ${params.ddi_examples_pool_factor} \\
        --seed      ${params.sampling_seed} \\
        --tiers     ${shellQuote(tiers)} \\
        ${clans_arg} \\
        ${regions_arg} \\
        ${dat_arg}
    """
}

// DDI mode: GO annotations per Pfam family, for the ILP sampler's Jaccard term and the GO bias attributes.
process PFAM2GO {
    publishDir(path: "${params.outdir}/_shared/data", mode: 'copy')
    label 'error_retry'

    input:
    path pfam2go  // local pfam2go, or [] to download it
    path go_obo   // local go-basic.obo, or [] to download it

    output:
    path "go_annotations.tsv"

    script:
    def pfam2go_arg = pfam2go ? "--pfam2go ${shellQuote(pfam2go)}" : ''
    def obo_arg     = go_obo  ? "--go-obo ${shellQuote(go_obo)}"   : ''
    """
    pfam2go.py ${pfam2go_arg} ${obo_arg}
    """
}

process GET_LENGTHS {
    tag "${meta.id}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("lengths.tsv")

    script:
    """
    { printf 'protein_id\\tlength\\n'; \
      awk '/^>/{if(acc) print acc"\\t"len; acc=substr(\$1,2); len=0; next} {len+=length(\$0)} END{if(acc) print acc"\\t"len}' ${fasta} \
          | sort; \
    } > lengths.tsv
    """
}

// Splits the shared FETCH_DATA/GET_LENGTHS batch back out per dataset, so
// downstream steps (e.g. BLAST) see only this dataset's own proteins.
process SUBSET_FETCHED_DATA {
    publishDir(path: { "${params.outdir}/${meta.id}/data" }, mode: 'copy', saveAs: { f -> f == 'lengths.tsv' ? null : f })
    tag "${meta.id}"

    input:
    tuple val(meta), path(ppis)
    path shared_sequences,      stageAs: 'shared_sequences.fasta'
    path shared_go_annotations, stageAs: 'shared_go_annotations.tsv'
    path shared_species,        stageAs: 'shared_species.tsv'
    path shared_lengths,        stageAs: 'shared_lengths.tsv'
    path shared_instances,      stageAs: 'shared_instances.tsv'

    output:
    tuple val(meta), path("sequences.fasta"),    emit: sequences
    tuple val(meta), path("go_annotations.tsv"), emit: go_annotations, optional: true
    tuple val(meta), path("species.tsv"),        emit: species
    tuple val(meta), path("lengths.tsv"),        emit: lengths
    tuple val(meta), path("instances.tsv"),      emit: instances, optional: true

    script:
    def go_arg = shared_go_annotations ? "--go_annotations ${shared_go_annotations} --out_go_annotations go_annotations.tsv" : ''
    def instances_arg = shared_instances ? "--instances ${shared_instances} --out_instances instances.tsv" : ''
    """
    subset_fetched_data.py \\
        --ppis ${ppis} \\
        --sequences ${shared_sequences} \\
        ${go_arg} \\
        --species ${shared_species} \\
        --lengths ${shared_lengths} \\
        --out_sequences sequences.fasta \\
        ${instances_arg} \\
        --out_species species.tsv \\
        --out_lengths lengths.tsv
    """
}

// no_self_pairs: drops protein1 == protein2 rows from a dataset's ppis and candidate_network.
process FILTER_SELF_PAIRS {
    tag "${meta.id}"

    input:
    // Staged under fixed names: an input called ppis_no_self.csv would otherwise be overwritten by its own output.
    tuple val(meta), path(ppis, stageAs: 'ppis_in.csv'), path(candidate_network, stageAs: 'candidate_network_in.csv')  // candidate_network: [] if none

    output:
    tuple val(meta), path("ppis_no_self.csv"), emit: ppis
    tuple val(meta), path("candidate_network_no_self.csv"), emit: candidate_network, optional: true

    script:
    def cand_cmd = candidate_network ? "filter_self_pairs.py ${candidate_network} candidate_network_no_self.csv" : ''
    """
    filter_self_pairs.py ${ppis} ppis_no_self.csv
    ${cand_cmd}
    """
}
