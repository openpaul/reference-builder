TCR_GENES = [
    "TRAV",
    "TRAJ",
    "TRBV",
    "TRBD",
    "TRBJ",
    "TRDV",
    "TRDD",
    "TRDJ",
    "TRGV",
    "TRGJ",
]


rule download_tc_ki_file:
    output:
        fasta = "results/tcr_karolinska/{gene}.fasta"
    params:
        base_url = lambda wc: f"{config['urls']['tcr_karolinska']}/{wc.gene}.fasta"
    localrule: True
    shell:
        """
        wget -O {output.fasta} {params.base_url}
        """


rule get_tc_ki:
    input:
        expand("results/tcr_karolinska/{gene}.fasta", gene=TCR_GENES)


