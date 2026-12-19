include { FETCH_DOMAIN_META; PFAM2GO; GET_LENGTHS as GET_LENGTHS_DDI; GET_LENGTHS as GET_LENGTHS_SHARED_DDI; SUBSET_FETCHED_DATA } from '../processes/data_prep'

// DATA_PREP's DDI-mode counterpart: turns the Pfam family accessions in the
// interaction file into sampled domain instances (sequences, species, lengths)
// plus instances.tsv, mapping every instance to its family, clan and parent
// protein. Families are fetched once under a shared meta, then split back out.
// GO annotations and domain co-occurrence are per Pfam family.
workflow DATA_PREP_DDI {
    take:
    datasets_ch  // tuple(meta, files): ppis, sequences, species, domain_instances, cooccurrence

    main:
    branched = datasets_ch.branch { meta, f ->
        precomputed: f.sequences && f.species && f.domain_instances
            return tuple(meta, f.sequences, f.species, f.domain_instances, f.cooccurrence)
        needs_fetch: true
            return tuple(meta, f.ppis)
    }

    precomputed_sequences = branched.precomputed.map { meta, sequences, species, domain_instances, cooc -> tuple(meta, sequences) }
    precomputed_species   = branched.precomputed.map { meta, sequences, species, domain_instances, cooc -> tuple(meta, species) }
    precomputed_instances = branched.precomputed.map { meta, sequences, species, domain_instances, cooc -> tuple(meta, domain_instances) }
    precomputed_lengths   = GET_LENGTHS_DDI(precomputed_sequences)

    // protein1/protein2 hold Pfam family accessions in DDI mode.
    families_list = branched.needs_fetch
        .flatMap { meta, ddis -> ddis.splitCsv(header: true).collectMany { row -> [row.protein1.trim(), row.protein2.trim()] } }
        .unique()
        .collectFile(name: 'families.txt', newLine: true, sort: true)

    // Optional local copies of the release-wide Pfam reference files.
    clans_ch = params.pfam_clans
        ? channel.value(file(params.pfam_clans, checkIfExists: true))
        : channel.value([])

    regions_ch = params.pfam_regions
        ? channel.value(file(params.pfam_regions, checkIfExists: true))
        : channel.value([])

    // UniProt flat files supplying sequence, taxon and review flag, Swiss-Prot
    // first; a List or a comma-separated string.
    def dat_raw = !params.uniprot_dat
        ? []
        : (params.uniprot_dat instanceof List ? params.uniprot_dat : params.uniprot_dat.toString().split(','))
    def dat_files = dat_raw.collect { it.toString().trim() }.findAll { it }.collect { file(it, checkIfExists: true) }
    dat_ch = channel.value(dat_files)

    shared_fetch   = FETCH_DOMAIN_META(
        families_list.map { families -> tuple([id: "_shared"], families) },
        clans_ch,
        regions_ch,
        dat_ch,
    )
    shared_lengths = GET_LENGTHS_SHARED_DDI(shared_fetch.sequences)

    go_ch = PFAM2GO(
        params.pfam2go ? file(params.pfam2go, checkIfExists: true) : [],
        params.go_obo  ? file(params.go_obo,  checkIfExists: true) : [],
    )

    subset_out = SUBSET_FETCHED_DATA(
        branched.needs_fetch,
        shared_fetch.sequences.map       { meta, f -> f }.first(),
        channel.value([]),
        shared_fetch.species.map         { meta, f -> f }.first(),
        shared_lengths.map                { meta, f -> f }.first(),
        shared_fetch.instances.map       { meta, f -> f }.first(),
    )

    emit:
    sequences      = precomputed_sequences.mix(subset_out.sequences)
    go_annotations = datasets_ch.combine(go_ch).map { meta, f, go -> tuple(meta, go) }
    species        = precomputed_species.mix(subset_out.species)
    lengths        = precomputed_lengths.mix(subset_out.lengths)
    instances      = precomputed_instances.mix(subset_out.instances)
    // A precomputed row skips the Pfam pass that counts it, so it gets the supplied file or [].
    cooccurrence   = branched.precomputed.map { meta, sequences, species, domain_instances, cooc -> tuple(meta, cooc) }
        .mix(branched.needs_fetch.combine(shared_fetch.cooccurrence.map { meta, f -> f }).map { meta, ppis, f -> tuple(meta, f) })
    // At most one item, under the "_shared" meta: never join() it per dataset.
    dropped_families = shared_fetch.dropped_families
}
