# Build one drop-in IGBlast reference tree using imgt-style naming for compatibility.
rule igblast_prepare_inputs:
    input:
        IGH_V=rules.ig_airr_functional.output.IGH_VDJ_V,
        IGH_V_GAPPED=rules.ig_airr_functional.output.IGH_VDJ_V_gapped,
        IGH_D=rules.ig_airr_functional.output.IGH_VDJ_D,
        IGH_J=rules.ig_airr_functional.output.IGH_VDJ_J,
        IGK_V=rules.ig_airr_functional.output.IGK_V,
        IGK_V_GAPPED=rules.ig_airr_functional.output.IGK_V_gapped,
        IGK_J=rules.ig_airr_functional.output.IGK_J,
        IGL_V=rules.ig_airr_functional.output.IGL_V,
        IGL_V_GAPPED=rules.ig_airr_functional.output.IGL_V_gapped,
        IGL_J=rules.ig_airr_functional.output.IGL_J,
        IG_C_CLEAN=rules.build_clean_ig_c.output.IG_C,
        TRAV="results/tcr_karolinska/TRAV.fasta",
        TRAV_GAPPED="results/tcr_karolinska/TRAV_gapped.fasta",
        TRAJ="results/tcr_karolinska/TRAJ.fasta",
        TRBV="results/tcr_karolinska/TRBV.fasta",
        TRBV_GAPPED="results/tcr_karolinska/TRBV_gapped.fasta",
        TRBD="results/tcr_karolinska/TRBD.fasta",
        TRBJ="results/tcr_karolinska/TRBJ.fasta",
        TRDV="results/tcr_karolinska/TRDV.fasta",
        TRDV_GAPPED="results/tcr_karolinska/TRDV_gapped.fasta",
        TRDD="results/tcr_karolinska/TRDD.fasta",
        TRDJ="results/tcr_karolinska/TRDJ.fasta",
        TRGV="results/tcr_karolinska/TRGV.fasta",
        TRGV_GAPPED="results/tcr_karolinska/TRGV_gapped.fasta",
        TRGJ="results/tcr_karolinska/TRGJ.fasta",
        TR_C="results/tcr_imgt/TR_C.fasta",
    output:
        IG_V="results/igblast_reference/igblast/fasta/imgt_human_ig_v.fasta",
        IG_D="results/igblast_reference/igblast/fasta/imgt_human_ig_d.fasta",
        IG_J="results/igblast_reference/igblast/fasta/imgt_human_ig_j.fasta",
        IG_C="results/igblast_reference/igblast/fasta/imgt_human_ig_c.fasta",
        TR_V="results/igblast_reference/igblast/fasta/imgt_human_tr_v.fasta",
        TR_D="results/igblast_reference/igblast/fasta/imgt_human_tr_d.fasta",
        TR_J="results/igblast_reference/igblast/fasta/imgt_human_tr_j.fasta",
        TR_C="results/igblast_reference/igblast/fasta/imgt_human_tr_c.fasta",
        GERMLINE_V="results/igblast_reference/germlines/imgt/human/vdj/imgt_human_ig_v.fasta",
        GERMLINE_D="results/igblast_reference/germlines/imgt/human/vdj/imgt_human_ig_d.fasta",
        GERMLINE_J="results/igblast_reference/germlines/imgt/human/vdj/imgt_human_ig_j.fasta",
        GERMLINE_C="results/igblast_reference/germlines/imgt/human/constant/imgt_human_ig_c.fasta",
        GERMLINE_IGHV="results/igblast_reference/germlines/imgt/human/vdj/imgt_human_IGHV.fasta",
        GERMLINE_IGHD="results/igblast_reference/germlines/imgt/human/vdj/imgt_human_IGHD.fasta",
        GERMLINE_IGHJ="results/igblast_reference/germlines/imgt/human/vdj/imgt_human_IGHJ.fasta",
        GERMLINE_IGKV="results/igblast_reference/germlines/imgt/human/vdj/imgt_human_IGKV.fasta",
        GERMLINE_IGKJ="results/igblast_reference/germlines/imgt/human/vdj/imgt_human_IGKJ.fasta",
        GERMLINE_IGLV="results/igblast_reference/germlines/imgt/human/vdj/imgt_human_IGLV.fasta",
        GERMLINE_IGLJ="results/igblast_reference/germlines/imgt/human/vdj/imgt_human_IGLJ.fasta",
        GERMLINE_TR_V="results/igblast_reference/germlines/imgt/human/vdj/imgt_human_tr_v.fasta",
        GERMLINE_TR_D="results/igblast_reference/germlines/imgt/human/vdj/imgt_human_tr_d.fasta",
        GERMLINE_TR_J="results/igblast_reference/germlines/imgt/human/vdj/imgt_human_tr_j.fasta",
    localrule: True
    shell:
        """
        set -euo pipefail

        mkdir -p results/igblast_reference/igblast/fasta
        mkdir -p results/igblast_reference/igblast/optional_file
        mkdir -p results/igblast_reference/germlines/imgt/human/vdj
        mkdir -p results/igblast_reference/germlines/imgt/human/constant

        cat {input.IGH_V} {input.IGK_V} {input.IGL_V} >{output.IG_V}

        cp {input.IGH_D} {output.IG_D}

        cat {input.IGH_J} {input.IGK_J} {input.IGL_J} >{output.IG_J}

        cp {input.IG_C_CLEAN} {output.IG_C}

        cat {input.TRAV} {input.TRBV} {input.TRDV} {input.TRGV} >{output.TR_V}

        cat {input.TRBD} {input.TRDD} >{output.TR_D}

        cat {input.TRAJ} {input.TRBJ} {input.TRDJ} {input.TRGJ} >{output.TR_J}
        cp {input.TR_C} {output.TR_C}

        cat {input.IGH_V_GAPPED} {input.IGK_V_GAPPED} {input.IGL_V_GAPPED} >{output.GERMLINE_V}
        cp {output.IG_D} {output.GERMLINE_D}
        cp {output.IG_J} {output.GERMLINE_J}
        cp {output.IG_C} {output.GERMLINE_C}
        cp {input.IGH_V_GAPPED} {output.GERMLINE_IGHV}
        cp {input.IGH_D} {output.GERMLINE_IGHD}
        cp {input.IGH_J} {output.GERMLINE_IGHJ}
        cp {input.IGK_V_GAPPED} {output.GERMLINE_IGKV}
        cp {input.IGK_J} {output.GERMLINE_IGKJ}
        cp {input.IGL_V_GAPPED} {output.GERMLINE_IGLV}
        cp {input.IGL_J} {output.GERMLINE_IGLJ}
        cat {input.TRAV_GAPPED} {input.TRBV_GAPPED} {input.TRDV_GAPPED} {input.TRGV_GAPPED} >{output.GERMLINE_TR_V}
        cp {output.TR_D} {output.GERMLINE_TR_D}
        cp {output.TR_J} {output.GERMLINE_TR_J}
        """


rule igblast_make_databases:
    input:
        IG_V=rules.igblast_prepare_inputs.output.IG_V,
        IG_D=rules.igblast_prepare_inputs.output.IG_D,
        IG_J=rules.igblast_prepare_inputs.output.IG_J,
        IG_C=rules.igblast_prepare_inputs.output.IG_C,
        TR_V=rules.igblast_prepare_inputs.output.TR_V,
        TR_D=rules.igblast_prepare_inputs.output.TR_D,
        TR_J=rules.igblast_prepare_inputs.output.TR_J,
        TR_C=rules.igblast_prepare_inputs.output.TR_C,
    output:
        DONE="results/igblast_reference/igblast/database/.build_complete",
    log:
        "logs/igblast_make_databases.log",
    container:
        config["containers"]["immcantation"]
    shell:
        """
        set -euo pipefail

        mkdir -p results/igblast_reference/igblast/database
        mkdir -p results/igblast_reference/igblast/internal_data
        mkdir -p results/igblast_reference/igblast/optional_file
        mkdir -p results/igblast_reference/blast/human

        for f in {input.IG_V} {input.IG_D} {input.IG_J} {input.IG_C} {input.TR_V} {input.TR_D} {input.TR_J} {input.TR_C}; do
            stem="$(basename "$f" .fasta)"
            makeblastdb \
                -parse_seqids \
                -dbtype nucl \
                -input_type fasta \
                -in "$f" \
                -out "results/igblast_reference/igblast/database/$stem" \
                >>{log} 2>&1
        done

        cp -a /usr/local/share/igblast/internal_data/. results/igblast_reference/igblast/internal_data/
        cp -a /usr/local/share/igblast/optional_file/. results/igblast_reference/igblast/optional_file/

        cp {input.IG_C} results/igblast_reference/blast/human/human_BCR_C.fasta
        makeblastdb \
            -parse_seqids \
            -dbtype nucl \
            -input_type fasta \
            -in results/igblast_reference/blast/human/human_BCR_C.fasta \
            -out results/igblast_reference/blast/human/human_BCR_C.fasta \
            >>{log} 2>&1

        date -Iseconds >{output.DONE}
        """


rule reference_inventory_report:
    input:
        IMGT_IGHV="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_IGHV.fasta",
        IMGT_IGHD="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_IGHD.fasta",
        IMGT_IGHJ="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_IGHJ.fasta",
        IMGT_IGKV="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_IGKV.fasta",
        IMGT_IGKJ="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_IGKJ.fasta",
        IMGT_IGLV="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_IGLV.fasta",
        IMGT_IGLJ="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_IGLJ.fasta",
        IMGT_TRAV="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_TRAV.fasta",
        IMGT_TRAJ="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_TRAJ.fasta",
        IMGT_TRBV="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_TRBV.fasta",
        IMGT_TRBD="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_TRBD.fasta",
        IMGT_TRBJ="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_TRBJ.fasta",
        IMGT_TRDV="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_TRDV.fasta",
        IMGT_TRDD="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_TRDD.fasta",
        IMGT_TRDJ="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_TRDJ.fasta",
        IMGT_TRGV="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_TRGV.fasta",
        IMGT_TRGJ="results/containers/sc-dandelion_base_sandbox/share/database/germlines/imgt/human/vdj/imgt_human_TRGJ.fasta",
        IMGT_IG_C="results/containers/sc-dandelion_base_sandbox/share/database/igblast/fasta/imgt_human_ig_c.fasta",
        IMGT_TR_C="results/containers/sc-dandelion_base_sandbox/share/database/igblast/fasta/imgt_human_tr_c.fasta",
        OGRDB_IGHV="results/ig_airr/complete/Homo_sapiens_IGH_VDJ_IGH_V.fasta",
        OGRDB_IGHD="results/ig_airr/complete/Homo_sapiens_IGH_VDJ_IGH_D.fasta",
        OGRDB_IGHJ="results/ig_airr/complete/Homo_sapiens_IGH_VDJ_IGH_J.fasta",
        OGRDB_IGKV="results/ig_airr/complete/Homo_sapiens_IGK_V.fasta",
        OGRDB_IGKJ="results/ig_airr/complete/Homo_sapiens_IGK_J.fasta",
        OGRDB_IGLV="results/ig_airr/complete/Homo_sapiens_IGL_V.fasta",
        OGRDB_IGLJ="results/ig_airr/complete/Homo_sapiens_IGL_J.fasta",
        OGRDB_IGHC="results/ig_airr/complete/Homo_sapiens_IGHC_IGH_C.fasta",
        OGRDB_JSON_IGHVDJ="results/ig_airr/complete/Homo_sapiens_IGH_VDJ_IGH.json",
        OGRDB_JSON_IGK="results/ig_airr/complete/Homo_sapiens_IGK.json",
        OGRDB_JSON_IGL="results/ig_airr/complete/Homo_sapiens_IGL.json",
        OGRDB_JSON_IGHC="results/ig_airr/complete/Homo_sapiens_IGHC_IGH.json",
        FUNC_IGHV="results/ig_airr/functional/Homo_sapiens_IGH_VDJ_IGH_V.fasta",
        FUNC_IGHD="results/ig_airr/functional/Homo_sapiens_IGH_VDJ_IGH_D.fasta",
        FUNC_IGHJ="results/ig_airr/functional/Homo_sapiens_IGH_VDJ_IGH_J.fasta",
        FUNC_IGKV="results/ig_airr/functional/Homo_sapiens_IGK_V.fasta",
        FUNC_IGKJ="results/ig_airr/functional/Homo_sapiens_IGK_J.fasta",
        FUNC_IGLV="results/ig_airr/functional/Homo_sapiens_IGL_V.fasta",
        FUNC_IGLJ="results/ig_airr/functional/Homo_sapiens_IGL_J.fasta",
        FUNC_IGHC="results/ig_airr/functional/Homo_sapiens_IGHC_IGH_C.fasta",
        KI_TRAV="results/tcr_karolinska/TRAV.fasta",
        KI_TRAJ="results/tcr_karolinska/TRAJ.fasta",
        KI_TRBV="results/tcr_karolinska/TRBV.fasta",
        KI_TRBD="results/tcr_karolinska/TRBD.fasta",
        KI_TRBJ="results/tcr_karolinska/TRBJ.fasta",
        KI_TRDV="results/tcr_karolinska/TRDV.fasta",
        KI_TRDD="results/tcr_karolinska/TRDD.fasta",
        KI_TRDJ="results/tcr_karolinska/TRDJ.fasta",
        KI_TRGV="results/tcr_karolinska/TRGV.fasta",
        KI_TRGJ="results/tcr_karolinska/TRGJ.fasta",
    output:
        MASTER="results/reports/reference_inventory/master_table.csv",
        GENE_OVERVIEW="results/reports/reference_inventory/gene_overview.csv",
        LOCUS_OVERVIEW="results/reports/reference_inventory/locus_overview.csv",
        SEGMENT_OVERVIEW="results/reports/reference_inventory/segment_overview.csv",
        SEGMENT_ALLELE_COMPARISON="results/reports/reference_inventory/segment_allele_comparison.csv",
        SEGMENT_GENE_COMPARISON="results/reports/reference_inventory/segment_gene_comparison.csv",
    localrule: True
    shell:
        """
        set -euo pipefail

        python workflow/scripts/build_reference_inventory.py \
            --out-master {output.MASTER} \
            --out-gene-overview {output.GENE_OVERVIEW} \
            --out-locus-overview {output.LOCUS_OVERVIEW} \
            --out-segment-overview {output.SEGMENT_OVERVIEW} \
            --out-segment-allele-comparison {output.SEGMENT_ALLELE_COMPARISON} \
            --out-segment-gene-comparison {output.SEGMENT_GENE_COMPARISON} \
            --imgt-fasta {input.IMGT_IGHV} {input.IMGT_IGHD} {input.IMGT_IGHJ} {input.IMGT_IGKV} {input.IMGT_IGKJ} {input.IMGT_IGLV} {input.IMGT_IGLJ} {input.IMGT_TRAV} {input.IMGT_TRAJ} {input.IMGT_TRBV} {input.IMGT_TRBD} {input.IMGT_TRBJ} {input.IMGT_TRDV} {input.IMGT_TRDD} {input.IMGT_TRDJ} {input.IMGT_TRGV} {input.IMGT_TRGJ} {input.IMGT_IG_C} {input.IMGT_TR_C} \
            --ogrdb-complete-fasta {input.OGRDB_IGHV} {input.OGRDB_IGHD} {input.OGRDB_IGHJ} {input.OGRDB_IGKV} {input.OGRDB_IGKJ} {input.OGRDB_IGLV} {input.OGRDB_IGLJ} {input.OGRDB_IGHC} \
            --ogrdb-complete-json {input.OGRDB_JSON_IGHVDJ} {input.OGRDB_JSON_IGK} {input.OGRDB_JSON_IGL} {input.OGRDB_JSON_IGHC} \
            --ogrdb-functional-fasta {input.FUNC_IGHV} {input.FUNC_IGHD} {input.FUNC_IGHJ} {input.FUNC_IGKV} {input.FUNC_IGKJ} {input.FUNC_IGLV} {input.FUNC_IGLJ} {input.FUNC_IGHC} \
            --karolinska-fasta {input.KI_TRAV} {input.KI_TRAJ} {input.KI_TRBV} {input.KI_TRBD} {input.KI_TRBJ} {input.KI_TRDV} {input.KI_TRDD} {input.KI_TRDJ} {input.KI_TRGV} {input.KI_TRGJ}
        """
