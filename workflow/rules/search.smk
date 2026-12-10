# ============================================================
# Tumor search: sample-specific strings (SFS) of the tumor EC reads against the
# full index; vespa search drops duplicates and SFS over search.max_sfs_length.
# ============================================================


rule search_tumor:
    input:
        vespa_bin=VESPA_IN,
        fmd=fmd_outputs(FULL_FMD),
        reads=ec_reads("tumor"),
    output:
        sfs=TUMOR_SFS,
    params:
        vespa=VESPA,
        bsize=SRCH["bsize"],
        hpc=HPC_FLAG,
        max_length=SRCH["max_sfs_length"],
        checks=_search_checks(TUMOR_SFS, log("search_tumor")),
    threads: THREADS["vespa"]
    log:
        log("search_tumor"),
    benchmark:
        bench("search_tumor")
    shell:
        """
        {params.vespa} search --index {input.fmd[0]} --fastx {input.reads} \
            --bsize {params.bsize} --threads {threads} {params.hpc} \
            --max-length {params.max_length} > {output.sfs} 2> {log}
        {params.checks}
        """

