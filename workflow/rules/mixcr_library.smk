# MiXCR library built from the same assembled reference as the IgBlast database.
rule mixcr_build_library:
    input:
        IG_V_GAPPED=rules.igblast_prepare_inputs.output.GERMLINE_V,
        TR_V_GAPPED=rules.igblast_prepare_inputs.output.GERMLINE_TR_V,
        IG_D=rules.igblast_prepare_inputs.output.IG_D,
        TR_D=rules.igblast_prepare_inputs.output.TR_D,
        IG_J=rules.igblast_prepare_inputs.output.IG_J,
        TR_J=rules.igblast_prepare_inputs.output.TR_J,
        IG_C=rules.igblast_prepare_inputs.output.IG_C,
        TR_C=rules.igblast_prepare_inputs.output.TR_C,
    output:
        JSON="results/mixcr_reference/airr.json",
        FASTA="results/mixcr_reference/airr.fasta",
    log:
        "logs/mixcr_build_library.log",
    localrule: True
    shell:
        """
        python workflow/scripts/build_mixcr_library.py \
            --v-gapped {input.IG_V_GAPPED} {input.TR_V_GAPPED} \
            --d {input.IG_D} {input.TR_D} \
            --j {input.IG_J} {input.TR_J} \
            --c {input.IG_C} {input.TR_C} \
            --output-json {output.JSON} \
            --output-fasta {output.FASTA} \
            2> {log}
        """
