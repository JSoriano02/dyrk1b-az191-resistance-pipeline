process FOLDX_MUTAGENESIS {
    publishDir "${params.outdir}/03_mutants", mode: 'copy'

    input:
    path wt_pdb
    path mutations_csv

    output:
    path "*_mutant.pdb",          emit: mutant_pdbs
    path "*_ddg_replicas.csv",    emit: ddg_replicas
    path "foldx_ddg_summary.csv", emit: ddg_summary

    script:
    """
    # 1. Create a physical copy while simultaneously removing any Windows
    # carriage returns (CRLF to LF) that crash FoldX
    tr -d '\\r' < ${wt_pdb} > ./physical_WT.pdb

    # 2. Force read-write permissions (FoldX C++ core bug workaround)
    chmod 644 ./physical_WT.pdb

    # 3. Check if the file was processed successfully and is not empty
    if [ ! -s physical_WT.pdb ]; then
        echo "Critical Error: physical_WT.pdb is empty. Cleaning step may have failed."
        exit 1
    fi

    # 4. Verify and copy rotabase.txt (path configurable via params.rotabase)
    ROTABASE_PATH="${params.rotabase}"
    if [ ! -f "\$ROTABASE_PATH" ]; then
        echo "Critical Error: rotabase.txt not found at \${ROTABASE_PATH}"
        echo "FoldX 4 requires rotabase.txt. Set its location with:"
        echo "    nextflow run main.nf --rotabase /path/to/rotabase.txt"
        exit 1
    fi
    cp "\$ROTABASE_PATH" ./rotabase.txt

    # 5. Execute the python script passing the fixed physical copy and number of replicas
    run_foldx.py -i ${mutations_csv} -p physical_WT.pdb --runs ${params.foldx_runs}
    """
}