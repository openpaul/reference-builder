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
        fasta="results/tcr_karolinska/{gene}.fasta",
    localrule: True
    params:
        base_url=lambda wc: f"{config['urls']['tcr_karolinska']}/{wc.gene}.fasta",
    shell:
        """
        wget -O {output.fasta} {params.base_url}
        """


rule get_imgt_tcr_v_gapped:
    input:
        SANDBOX="results/containers/sc-dandelion_base_sandbox",
    output:
        TRAV_gapped="results/tcr_imgt/TRAV_gapped.fasta",
        TRBV_gapped="results/tcr_imgt/TRBV_gapped.fasta",
        TRDV_gapped="results/tcr_imgt/TRDV_gapped.fasta",
        TRGV_gapped="results/tcr_imgt/TRGV_gapped.fasta",
    localrule: True
    shell:
        """
        # copy IMGT gapped V references from the downloaded sandbox
        mkdir -p results/tcr_imgt
        cp {input.SANDBOX}/share/database/germlines/imgt/human/vdj/imgt_human_TRAV.fasta {output.TRAV_gapped}
        cp {input.SANDBOX}/share/database/germlines/imgt/human/vdj/imgt_human_TRBV.fasta {output.TRBV_gapped}
        cp {input.SANDBOX}/share/database/germlines/imgt/human/vdj/imgt_human_TRDV.fasta {output.TRDV_gapped}
        cp {input.SANDBOX}/share/database/germlines/imgt/human/vdj/imgt_human_TRGV.fasta {output.TRGV_gapped}
        """


rule get_imgt_tcr_c:
    input:
        SANDBOX="results/containers/sc-dandelion_base_sandbox",
    output:
        TR_C="results/tcr_imgt/TR_C.fasta",
    localrule: True
    shell:
        """
        set -euo pipefail
        # copy IMGT TCR constant sequences from the downloaded sandbox
        mkdir -p results/tcr_imgt
        cp {input.SANDBOX}/share/database/igblast/fasta/imgt_human_tr_c.fasta {output.TR_C}
        """

# rule to ensure we have imgt gapped v_viles
rule ki_tcr_v_gapping:
    input:
        TRAV="results/tcr_karolinska/TRAV.fasta",
        TRBV="results/tcr_karolinska/TRBV.fasta",
        TRDV="results/tcr_karolinska/TRDV.fasta",
        TRGV="results/tcr_karolinska/TRGV.fasta",
        TRAV_gapped="results/tcr_imgt/TRAV_gapped.fasta",
        TRBV_gapped="results/tcr_imgt/TRBV_gapped.fasta",
        TRDV_gapped="results/tcr_imgt/TRDV_gapped.fasta",
        TRGV_gapped="results/tcr_imgt/TRGV_gapped.fasta",
    output:
        TRAV_gapped="results/tcr_karolinska/TRAV_gapped.fasta",
        TRBV_gapped="results/tcr_karolinska/TRBV_gapped.fasta",
        TRDV_gapped="results/tcr_karolinska/TRDV_gapped.fasta",
        TRGV_gapped="results/tcr_karolinska/TRGV_gapped.fasta",
    shell:
        """
        # Use receptor-utils gapping against IMGT gapped templates.
        gap_sequences {input.TRAV} {input.TRAV_gapped} {output.TRAV_gapped}
        gap_sequences {input.TRBV} {input.TRBV_gapped} {output.TRBV_gapped}
        gap_sequences {input.TRDV} {input.TRDV_gapped} {output.TRDV_gapped}
        gap_sequences {input.TRGV} {input.TRGV_gapped} {output.TRGV_gapped}
        """
