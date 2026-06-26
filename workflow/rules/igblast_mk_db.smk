# Build one drop-in IGBlast reference tree usable by dandelion and immcantation.
rule igblast_prepare_inputs:
    input:
        IGH_V = rules.ig_airr_functional.output.IGH_VDJ_V,
        IGH_D = rules.ig_airr_functional.output.IGH_VDJ_D,
        IGH_J = rules.ig_airr_functional.output.IGH_VDJ_J,
        IGK_V = rules.ig_airr_functional.output.IGK_V,
        IGK_J = rules.ig_airr_functional.output.IGK_J,
        IGL_V = rules.ig_airr_functional.output.IGL_V,
        IGL_J = rules.ig_airr_functional.output.IGL_J,
        IGH_C = rules.ig_airr_functional.output.IGH_C,
        IGH_AUX = rules.ig_airr_functional.output.IGH_AUX,
        IGK_AUX = rules.ig_airr_functional.output.IGK_AUX,
        IGL_AUX = rules.ig_airr_functional.output.IGL_AUX,
        TRAV = "results/tcr_karolinska/TRAV.fasta",
        TRAJ = "results/tcr_karolinska/TRAJ.fasta",
        TRBV = "results/tcr_karolinska/TRBV.fasta",
        TRBD = "results/tcr_karolinska/TRBD.fasta",
        TRBJ = "results/tcr_karolinska/TRBJ.fasta",
        TRDV = "results/tcr_karolinska/TRDV.fasta",
        TRDD = "results/tcr_karolinska/TRDD.fasta",
        TRDJ = "results/tcr_karolinska/TRDJ.fasta",
        TRGV = "results/tcr_karolinska/TRGV.fasta",
        TRGJ = "results/tcr_karolinska/TRGJ.fasta",
    output:
        IG_V = "results/igblast_reference/igblast/fasta/imgt_human_ig_v.fasta",
        IG_D = "results/igblast_reference/igblast/fasta/imgt_human_ig_d.fasta",
        IG_J = "results/igblast_reference/igblast/fasta/imgt_human_ig_j.fasta",
        IG_C = "results/igblast_reference/igblast/fasta/imgt_human_ig_c.fasta",
        TR_V = "results/igblast_reference/igblast/fasta/imgt_human_tr_v.fasta",
        TR_D = "results/igblast_reference/igblast/fasta/imgt_human_tr_d.fasta",
        TR_J = "results/igblast_reference/igblast/fasta/imgt_human_tr_j.fasta",
        AUX = "results/igblast_reference/igblast/optional_file/human_gl.aux",
        TCR_AUX = "results/igblast_reference/igblast/optional_file/human_tcr.aux",
        GERMLINE_V = "results/igblast_reference/germlines/imgt/human/vdj/imgt_human_ig_v.fasta",
        GERMLINE_D = "results/igblast_reference/germlines/imgt/human/vdj/imgt_human_ig_d.fasta",
        GERMLINE_J = "results/igblast_reference/germlines/imgt/human/vdj/imgt_human_ig_j.fasta",
        GERMLINE_C = "results/igblast_reference/germlines/imgt/human/constant/imgt_human_ig_c.fasta",
        GERMLINE_TR_V = "results/igblast_reference/germlines/imgt/human/vdj/imgt_human_tr_v.fasta",
        GERMLINE_TR_D = "results/igblast_reference/germlines/imgt/human/vdj/imgt_human_tr_d.fasta",
        GERMLINE_TR_J = "results/igblast_reference/germlines/imgt/human/vdj/imgt_human_tr_j.fasta",
    localrule: True
    shell:
        """
        set -euo pipefail

        mkdir -p results/igblast_reference/igblast/fasta
        mkdir -p results/igblast_reference/igblast/optional_file
        mkdir -p results/igblast_reference/germlines/imgt/human/vdj
        mkdir -p results/igblast_reference/germlines/imgt/human/constant

        {{
            cat {input.IGH_V}
            echo
            cat {input.IGK_V}
            echo
            cat {input.IGL_V}
            echo
        }} > {output.IG_V}

        cp {input.IGH_D} {output.IG_D}

        {{
            cat {input.IGH_J}
            echo
            cat {input.IGK_J}
            echo
            cat {input.IGL_J}
            echo
        }} > {output.IG_J}

        cp {input.IGH_C} {output.IG_C}

        {{
            cat {input.TRAV}
            echo
            cat {input.TRBV}
            echo
            cat {input.TRDV}
            echo
            cat {input.TRGV}
            echo
        }} > {output.TR_V}

        {{
            cat {input.TRBD}
            echo
            cat {input.TRDD}
            echo
        }} > {output.TR_D}

        {{
            cat {input.TRAJ}
            echo
            cat {input.TRBJ}
            echo
            cat {input.TRDJ}
            echo
            cat {input.TRGJ}
            echo
        }} > {output.TR_J}

        # Keep first occurrence per gene name while combining AIRR aux files.
        awk 'NF > 0 && !seen[$1]++' {input.IGH_AUX} {input.IGK_AUX} {input.IGL_AUX} > {output.AUX}

        # TCR Karolinska data do not ship IGBlast aux metadata; keep header-only placeholder.
        printf '#name\tj_codon_frame\tchain_type\tj_cdr3_end\textra_bps\n' > {output.TCR_AUX}

        cp {output.IG_V} {output.GERMLINE_V}
        cp {output.IG_D} {output.GERMLINE_D}
        cp {output.IG_J} {output.GERMLINE_J}
        cp {output.IG_C} {output.GERMLINE_C}
        cp {output.TR_V} {output.GERMLINE_TR_V}
        cp {output.TR_D} {output.GERMLINE_TR_D}
        cp {output.TR_J} {output.GERMLINE_TR_J}
        """


rule igblast_make_databases:
    input:
        IG_V = rules.igblast_prepare_inputs.output.IG_V,
        IG_D = rules.igblast_prepare_inputs.output.IG_D,
        IG_J = rules.igblast_prepare_inputs.output.IG_J,
        IG_C = rules.igblast_prepare_inputs.output.IG_C,
        TR_V = rules.igblast_prepare_inputs.output.TR_V,
        TR_D = rules.igblast_prepare_inputs.output.TR_D,
        TR_J = rules.igblast_prepare_inputs.output.TR_J,
        AUX = rules.igblast_prepare_inputs.output.AUX,
        TCR_AUX = rules.igblast_prepare_inputs.output.TCR_AUX,
    output:
        DONE = "results/igblast_reference/igblast/database/.build_complete",
    container: config['containers']['immcantation']
    shell:
        """
        set -euo pipefail

        mkdir -p results/igblast_reference/igblast/database
        mkdir -p results/igblast_reference/igblast/internal_data
        mkdir -p results/igblast_reference/igblast/optional_file
        mkdir -p results/igblast_reference/blast/human

        for f in {input.IG_V} {input.IG_D} {input.IG_J} {input.IG_C} {input.TR_V} {input.TR_D} {input.TR_J}; do
            stem="$(basename "$f" .fasta)"
            makeblastdb \
                -parse_seqids \
                -dbtype nucl \
                -input_type fasta \
                -in "$f" \
                -out "results/igblast_reference/igblast/database/$stem"
        done

        cp -a /usr/local/share/igblast/internal_data/. results/igblast_reference/igblast/internal_data/
        cp -a /usr/local/share/igblast/optional_file/. results/igblast_reference/igblast/optional_file/
        cp {input.AUX} results/igblast_reference/igblast/optional_file/human_gl.aux
        cp {input.TCR_AUX} results/igblast_reference/igblast/optional_file/human_tcr.aux

        cp {input.IG_C} results/igblast_reference/blast/human/human_BCR_C.fasta
        makeblastdb \
            -parse_seqids \
            -dbtype nucl \
            -input_type fasta \
            -in results/igblast_reference/blast/human/human_BCR_C.fasta \
            -out results/igblast_reference/blast/human/human_BCR_C

        date -Iseconds > {output.DONE}
        """


rule igblast_env_manifest:
    input:
        rules.igblast_make_databases.output.DONE,
    output:
        "results/igblast_reference/ENVIRONMENT_PATHS.txt",
    localrule: True
    shell:
        """
        set -euo pipefail

        cat > {output} << 'EOF'
export GERMLINE=results/igblast_reference/germlines/
export IGDATA=results/igblast_reference/igblast/
export BLASTDB=results/igblast_reference/blast/
EOF
        """

