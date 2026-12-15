include { RECENTRIFUGE } from '../../../modules/local/recentrifuge/main'

// True if a Kraken2 per-read file has a classified read (a line starting with "C<tab>"); stops at the first one
def hasClassifiedRead(assignments) {
    def found = false
    file(assignments).withReader { reader ->
        String line
        while (!found && (line = reader.readLine()) != null) {
            found = line.startsWith('C	')
        }
    }
    return found
}

workflow CONTAMINATION {
    take:
    ch_assignments   // [ meta, classifiedreads.txt ]
    taxdump          // path: directory with nodes.dmp + names.dmp

    main:
    // Recentrifuge stops the run on a file without a classified read (empty, or only unclassified
    // reads), so those samples are left out of it, with a warning
    ch_split = ch_assignments.branch { _meta, f ->
        classified: hasClassifiedRead(f)
        empty: true
    }
    ch_split.empty.subscribe { meta, _f ->
        log.warn "CONTAMINATION: sample '${meta.id}' has no classified reads; excluded from Recentrifuge${meta.is_control ? ' (a negative control: its taxa are not subtracted)' : ''}"
    }
    ch_kept = ch_split.classified

    ch_controls = ch_kept.filter { meta, _f -> meta.is_control }.map { meta, _f -> meta.id }.collect().ifEmpty([])
    ch_files    = ch_kept.map { _meta, f -> f }.collect()
        .ifEmpty { error "CONTAMINATION: no sample has a classified read; Recentrifuge cannot run" }

    RECENTRIFUGE(ch_controls, ch_files, channel.value(file(taxdump, checkIfExists: true)))

    emit:
    rcf_csv  = RECENTRIFUGE.out.csv
    rcf_stat = RECENTRIFUGE.out.stat.ifEmpty([])   // [] when there are no negative controls
    samples  = ch_kept.map { meta, _f -> meta.id }.collect().map { it.sort() }   // ids in the Recentrifuge CSV
    html     = RECENTRIFUGE.out.html.mix(RECENTRIFUGE.out.controls_html)
    versions = RECENTRIFUGE.out.versions
}
