process FILTER_MUTATIONS {
    // Instruct Nextflow to use Conda to install pandas automatically

    input:
    path gdc_tsv

    output:
    path "filtered_mutations.csv", emit: mutations_csv

    script:
    // An explicit list pins the analysed set; without one, fall back to the
    // most frequent variants in the table.
    def selection = params.mutations?.trim()
        ? "--mutations ${params.mutations}"
        : "-n ${params.top_mutations}"
    """
    # Nextflow automatically finds filter_mutations.py in the bin/ folder
    filter_mutations.py -i ${gdc_tsv} -o filtered_mutations.csv ${selection}
    """
}