# https://williamdlees.github.io/receptor_utils/_build/html/download_germline_set.html#download-germline-set
AIRR_SETS = {"IGK", "IGH_VDJ", "IGHC", "IGL"}

rule get_ig_airr:
    output:
        IGH_VDJ_V = "results/ig_airr/complete/Homo_sapiens_IGH_VDJ_IGH_V.fasta",
        IGH_VDJ_V_gapped = "results/ig_airr/complete/Homo_sapiens_IGH_VDJ_IGH_V_gapped.fasta",
        IGH_VDJ_J = "results/ig_airr/complete/Homo_sapiens_IGH_VDJ_IGH_J.fasta",
        IGH_VDJ_D = "results/ig_airr/complete/Homo_sapiens_IGH_VDJ_IGH_D.fasta",
        IGL_V = "results/ig_airr/complete/Homo_sapiens_IGL_V.fasta",
        IGL_V_gapped = "results/ig_airr/complete/Homo_sapiens_IGL_V_gapped.fasta",
        IGL_J = "results/ig_airr/complete/Homo_sapiens_IGL_J.fasta",
        IGK_V = "results/ig_airr/complete/Homo_sapiens_IGK_V.fasta",
        IGK_V_gapped = "results/ig_airr/complete/Homo_sapiens_IGK_V_gapped.fasta",
        IGK_J = "results/ig_airr/complete/Homo_sapiens_IGK_J.fasta",
        IGH_C = "results/ig_airr/complete/Homo_sapiens_IGHC_IGH_C.fasta",

        IGH_VDJ_JSON = "results/ig_airr/complete/Homo_sapiens_IGH_VDJ_IGH.json",
        IGH_C_JSON = "results/ig_airr/complete/Homo_sapiens_IGHC_IGH.json",
        IGK_JSON = "results/ig_airr/complete/Homo_sapiens_IGK.json",
        IGL_JSON = "results/ig_airr/complete/Homo_sapiens_IGL.json"
    params:
        folder = "results/ig_airr/complete/"
    localrule: True
    shell:
        """
        mkdir -p {params.folder} || true
        cd {params.folder}
        download_germline_set "Homo sapiens" "IGL" -f MULTI-IGBLAST
        download_germline_set "Homo sapiens" "IGK" -f MULTI-IGBLAST
        download_germline_set "Homo sapiens" "IGH" -f MULTI-IGBLAST -n IGHC
        download_germline_set "Homo sapiens" "IGH" -f MULTI-IGBLAST -n IGH_VDJ

 
        # same for AIRRC-JSON
        download_germline_set "Homo sapiens" "IGL" -f AIRRC-JSON
        download_germline_set "Homo sapiens" "IGK" -f AIRRC-JSON
        download_germline_set "Homo sapiens" "IGH" -f AIRRC-JSON -n IGHC
        download_germline_set "Homo sapiens" "IGH" -f AIRRC-JSON -n IGH_VDJ
        """


# Subset to only functional sequences
rule ig_airr_functional:
    input:
        IGH_VDJ_V = rules.get_ig_airr.output.IGH_VDJ_V,
        IGH_VDJ_V_gapped = rules.get_ig_airr.output.IGH_VDJ_V_gapped,
        IGH_VDJ_D = rules.get_ig_airr.output.IGH_VDJ_D,
        IGH_VDJ_J = rules.get_ig_airr.output.IGH_VDJ_J,
        IGH_VDJ_JSON = rules.get_ig_airr.output.IGH_VDJ_JSON,
        IGK_V = rules.get_ig_airr.output.IGK_V,
        IGK_V_gapped = rules.get_ig_airr.output.IGK_V_gapped,
        IGK_J = rules.get_ig_airr.output.IGK_J,
        IGK_JSON = rules.get_ig_airr.output.IGK_JSON,
        IGL_V = rules.get_ig_airr.output.IGL_V,
        IGL_V_gapped = rules.get_ig_airr.output.IGL_V_gapped,
        IGL_J = rules.get_ig_airr.output.IGL_J,
        IGL_JSON = rules.get_ig_airr.output.IGL_JSON,
        IGH_C = rules.get_ig_airr.output.IGH_C,
        IGH_C_JSON = rules.get_ig_airr.output.IGH_C_JSON,
        IGH_AUX = "results/ig_airr/complete/Homo_sapiens_IGH_VDJ_IGH.aux",
        IGK_AUX = "results/ig_airr/complete/Homo_sapiens_IGK.aux",
        IGL_AUX = "results/ig_airr/complete/Homo_sapiens_IGL.aux",
    output:
        IGH_VDJ_V = "results/ig_airr/functional/Homo_sapiens_IGH_VDJ_IGH_V.fasta",
        IGH_VDJ_V_gapped = "results/ig_airr/functional/Homo_sapiens_IGH_VDJ_IGH_V_gapped.fasta",
        IGH_VDJ_J = "results/ig_airr/functional/Homo_sapiens_IGH_VDJ_IGH_J.fasta",
        IGH_VDJ_D = "results/ig_airr/functional/Homo_sapiens_IGH_VDJ_IGH_D.fasta",
        IGL_J = "results/ig_airr/functional/Homo_sapiens_IGL_J.fasta",
        IGL_V = "results/ig_airr/functional/Homo_sapiens_IGL_V.fasta",
        IGL_V_gapped = "results/ig_airr/functional/Homo_sapiens_IGL_V_gapped.fasta",
        IGK_V = "results/ig_airr/functional/Homo_sapiens_IGK_V.fasta",
        IGK_V_gapped = "results/ig_airr/functional/Homo_sapiens_IGK_V_gapped.fasta",
        IGK_J = "results/ig_airr/functional/Homo_sapiens_IGK_J.fasta",
        IGH_C = "results/ig_airr/functional/Homo_sapiens_IGHC_IGH_C.fasta",
        IGH_AUX = "results/ig_airr/functional/Homo_sapiens_IGH_VDJ_IGH.aux",
        IGK_AUX = "results/ig_airr/functional/Homo_sapiens_IGK.aux",
        IGL_AUX = "results/ig_airr/functional/Homo_sapiens_IGL.aux",
    shell:
        """
        mkdir -p results/ig_airr/functional

        python workflow/scripts/subset_functional.py \
            --fasta {input.IGH_VDJ_V} \
            --json {input.IGH_VDJ_JSON} \
            --output {output.IGH_VDJ_V}

        python workflow/scripts/subset_functional.py \
            --fasta {input.IGH_VDJ_V_gapped} \
            --json {input.IGH_VDJ_JSON} \
            --output {output.IGH_VDJ_V_gapped} 

        python workflow/scripts/subset_functional.py \
            --fasta {input.IGH_VDJ_D} \
            --json {input.IGH_VDJ_JSON} \
            --output {output.IGH_VDJ_D}

        python workflow/scripts/subset_functional.py \
            --fasta {input.IGH_VDJ_J} \
            --json {input.IGH_VDJ_JSON} \
            --output {output.IGH_VDJ_J}

        python workflow/scripts/subset_functional.py \
            --fasta {input.IGK_V} \
            --json {input.IGK_JSON} \
            --output {output.IGK_V}

        python workflow/scripts/subset_functional.py \
            --fasta {input.IGK_V_gapped} \
            --json {input.IGK_JSON} \
            --output {output.IGK_V_gapped}

        python workflow/scripts/subset_functional.py \
            --fasta {input.IGK_J} \
            --json {input.IGK_JSON} \
            --output {output.IGK_J}

        python workflow/scripts/subset_functional.py \
            --fasta {input.IGL_V} \
            --json {input.IGL_JSON} \
            --output {output.IGL_V}
        
        python workflow/scripts/subset_functional.py \
            --fasta {input.IGL_V_gapped} \
            --json {input.IGL_JSON} \
            --output {output.IGL_V_gapped}

        python workflow/scripts/subset_functional.py \
            --fasta {input.IGL_J} \
            --json {input.IGL_JSON} \
            --output {output.IGL_J}

        python workflow/scripts/subset_functional.py \
            --fasta {input.IGH_C} \
            --json {input.IGH_C_JSON} \
            --output {output.IGH_C}

        python workflow/scripts/subset_aux_by_fasta.py \
            --fasta {output.IGH_VDJ_J} \
            --aux {input.IGH_AUX} \
            --output {output.IGH_AUX}

        python workflow/scripts/subset_aux_by_fasta.py \
            --fasta {output.IGK_J} \
            --aux {input.IGK_AUX} \
            --output {output.IGK_AUX}

        python workflow/scripts/subset_aux_by_fasta.py \
            --fasta {output.IGL_J} \
            --aux {input.IGL_AUX} \
            --output {output.IGL_AUX}
        """


rule build_clean_ig_c:
    input:
        IGH_C=rules.ig_airr_functional.output.IGH_C,
        SANDBOX="results/containers/sc-dandelion_base_sandbox",
    output:
        IG_C="results/ig_airr/functional/Homo_sapiens_IG_C_clean.fasta",
    localrule: True
    shell:
        """
        set -euo pipefail

        python workflow/scripts/build_ig_constant_reference.py \
            --custom-ighc {input.IGH_C} \
            --imgt-igc {input.SANDBOX}/share/database/igblast/fasta/imgt_human_ig_c.fasta \
            --output {output.IG_C}
        """