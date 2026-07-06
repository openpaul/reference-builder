NAME_REG = re.compile(
    r"(?P<fastqid>[\w+\d\-]+)_(S\d+)_(L\d+){0,1}_{0,1}(R1|R2|I1)_001\.fastq\.gz$"
)


def get_reads(wc, assay: str):
    patient = wc.patient

    df = (
        samples
        # lowercast them all
        .with_columns(
            [pl.col(c).str.to_lowercase() for c in ["patient", "assay", "tissue"]]
        )
        .filter(pl.col("patient") == patient.lower())
        .filter(pl.col("assay") == assay.lower())
        .filter(pl.col("tissue") == wc.tissue.lower())
    )
    if df.height == 0:
        return {f"{assay.lower()}_r1": [], f"{assay.lower()}_r2": []}

    r1_cols = [x for x in df.columns if "r1" in x.lower()]
    r2_cols = [x for x in df.columns if "r2" in x.lower()]

    r1s = df.select(r1_cols).to_series().drop_nulls().to_list()
    r2s = df.select(r2_cols).to_series().drop_nulls().to_list()
    return {f"{assay.lower()}_r1": r1s, f"{assay.lower()}_r2": r2s}


def get_BCR(wc) -> dict:
    assay = "BCR"
    return get_reads(wc, assay)


def get_TCR(wc) -> dict:
    assay = "TCRAB"
    ab = get_reads(wc, assay)
    assay = "TCR"
    tcr = get_reads(wc, assay)
    # merge both
    tcr_r1 = ab["tcrab_r1"] + tcr["tcr_r1"]
    tcr_r2 = ab["tcrab_r2"] + tcr["tcr_r2"]
    return {"tcr_r1": tcr_r1, "tcr_r2": tcr_r2}


def get_GEX(wc) -> dict:
    assay = "GEX"
    return get_reads(wc, assay)


def get_TCRgd(wc) -> dict:
    assay = "TCRgd"
    return get_reads(wc, assay)


def cellranger_input(wc):
    """
    This function is needed to ensure that once an assay is added and we run in
    single assay mode, we don't need to recompute other assays for the same patient
    and tissue.
    """
    if wc.what == "multi":
        bcr = get_BCR(wc)
        tcr = get_TCR(wc)
        gex = get_GEX(wc)
        tcrgd = get_TCRgd(wc)
        return {**bcr, **tcr, **gex, **tcrgd}
    elif wc.what == "bcr":
        return get_BCR(wc)
    elif wc.what == "tcrab":
        return get_TCR(wc)
    elif wc.what == "gex":
        return get_GEX(wc)
    elif wc.what == "tcrgd":
        return get_TCRgd(wc)
    else:
        raise ValueError(f"Unknown assay type {wc.what}")


rule cellranger_multi_config:
    input:
        unpack(cellranger_input),
        template="resources/GEX_config.csv",
        vdjreference=config["references"]["cellranger_vdj"],
        gexreference=config["references"]["cellranger_gex"],
        gdprimer=config["primer"]["TCRgd"],
    output:
        csv="results/cellranger/{what}/config/{patient}_{tissue}/config.csv",
    localrule: True
    run:
        from pathlib import Path
        import re

        ASSAYS = ["VDJ-B", "VDJ-T", "Gene Expression", "VDJ-T-GD"]
        libraries_added = 0


        def discover_fastq_id(file: str) -> str:
            # remove trailing regex like _S21_L008_R1_001.fastq.gz
            match = re.search(NAME_REG, file)
            if not match:
                print("NO MATCH")
                raise ValueError(f"File {file} does not match the expected pattern")
            return match.group("fastqid")


        def add_library(
            r1s: list[str], r2s: list[str], fout: open, assay: str = "VDJ-B"
        ) -> int:
            if assay not in ASSAYS:
                raise ValueError(f"Assay {assay} not recognized")
            if len(r1s) != len(r2s):
                raise ValueError(f"Number of R1 and R2 files do not match for {assay}")
            i = 0
            seen_folders = set()
            for r1, r2 in zip(r1s, r2s):
                fastq_id = discover_fastq_id(r1)
                folder = str(Path(r1).parent)
                new_folder = (fastq_id, folder, assay)
                if new_folder in seen_folders:
                    continue

                fout.write(f"{fastq_id},{folder},{assay}\n")
                i += 1
                seen_folders.add(new_folder)
            return i


        template_content = open(input.template).read()


        if wildcards.what != "tcrgd":
            # remove Gamma Delta enrichment line
            valid_lines = []
            for line in template_content.splitlines():
                if "GDENRICHMENT" in line:
                    continue
                valid_lines.append(line)
            template_content = "\n".join(valid_lines) + "\n"
        elif wildcards.what == "tcrgd":
            primer_path_abs = str(Path(input.gdprimer).resolve())
            # replace with enrichment primers
            primer_line = f"inner-enrichment-primers,{primer_path_abs}\n"
            template_content = template_content.replace("GDENRICHMENT", primer_line)

            # replace REFERNCE
        template_content = template_content.replace("GEXREFERENCE", input.gexreference)
        template_content = template_content.replace("VDJREFERENCE", input.vdjreference)
        # no we write and then add the libraries
        with open(output.csv, "w") as out_f:
            out_f.write(template_content)
            if wildcards.what == "multi":
                if hasattr(input, "bcr_r1") and len(input.bcr_r1) > 0:
                    libraries_added += add_library(
                        input.bcr_r1, input.bcr_r2, out_f, assay="VDJ-B"
                    )
                if hasattr(input, "tcr_r1") and len(input.tcr_r1) > 0:
                    libraries_added += add_library(
                        input.tcr_r1, input.tcr_r2, out_f, assay="VDJ-T"
                    )
                if hasattr(input, "gex_r1") and len(input.gex_r1) > 0:
                    libraries_added += add_library(
                        input.gex_r1, input.gex_r2, out_f, assay="Gene Expression"
                    )
            elif wildcards.what == "tcrgd":
                if hasattr(input, "tcrgd_r1") and len(input.tcrgd_r1) > 0:
                    libraries_added += add_library(
                        input.tcrgd_r1, input.tcrgd_r2, out_f, assay="VDJ-T-GD"
                    )
            elif wildcards.what == "tcrab":
                if hasattr(input, "tcr_r1") and len(input.tcr_r1) > 0:
                    libraries_added += add_library(
                        input.tcr_r1, input.tcr_r2, out_f, assay="VDJ-T"
                    )
            elif wildcards.what == "bcr":
                if hasattr(input, "bcr_r1") and len(input.bcr_r1) > 0:
                    libraries_added += add_library(
                        input.bcr_r1, input.bcr_r2, out_f, assay="VDJ-B"
                    )
            elif wildcards.what == "gex":
                if hasattr(input, "gex_r1") and len(input.gex_r1) > 0:
                    libraries_added += add_library(
                        input.gex_r1, input.gex_r2, out_f, assay="Gene Expression"
                    )
            else:
                raise ValueError(f"Unknown what {wildcards.what}")

        if libraries_added == 0:
            raise ValueError(
                f"No libraries were added for patient {wildcards.patient} tissue {wildcards.tissue} and assay {wildcards.what}"
            )


def cellranger_memory(wildcards, attempt):
    base_memory = 128  # 128 GB
    additional_memory = 30  # 30 GB per attempt
    return (base_memory + (attempt - 1) * additional_memory) * 1024


rule cellranger_multi:
    input:
        csv="results/cellranger/{what}/config/{patient}_{tissue}/config.csv",
        reference=config["references"]["cellranger_vdj"],
    output:
        done=touch(
            "results/cellranger/{what}/{patient}_{tissue}/.cellranger_multi.done"
        ),
    params:
        # Providing distinct sample names for multi-modal runs
        # So that results capture the workflow used
        sample=lambda wc: (
            f"{wc.patient}_{wc.tissue}_{wc.what}"
            if wc.what != "multi"
            else f"{wc.patient}_{wc.tissue}"
        ),
        outdir="results/cellranger/{what}/{patient}_{tissue}",
        workdir="results/cellranger/{what}/",
        localmem=lambda wildcards, resources: resources.mem_mb // 1024,  # Convert MB to GB
    resources:
        mem_mb=cellranger_memory,
        threads=12,
    container:
        config["containers"]["cellranger"]
    log:
        "logs/cellranger/{what}/{patient}_{tissue}.log",
    shadow:
        "shallow"
    shell:
        """
        export MRO_DISK_SPACE_CHECK=disable
        cellranger telemetry disable
        if [ -d "{params.outdir}" ]; then
            echo "Removing existing output directory {params.outdir}" >> {log}
            rm -rf {params.outdir}
        fi
        
        cellranger multi \
            --id={params.sample} \
            --csv=$(realpath {input.csv}) \
            --localcores={threads} \
            --localmem={params.localmem} \
            --output-dir={params.outdir} \
            --jobmode=local \
            &>> {log}
        echo "Cell Ranger multi completed for {params.sample}" >> {log}   
        # delete all but the outs directory to save space
        find {params.outdir} -mindepth 1 -maxdepth 1 ! -name outs -exec rm -rf {{}} +
        # delete all .bam files
        find {params.outdir}/outs -type f -regex '.*.bam$' -exec rm -f {{}} +
        # delete all .bai files
        find {params.outdir}/outs -type f -regex '.*.bai$' -exec rm -f {{}} +
        """


# This is a Snakmake hack to not need a checkpoint
# But might make it into a checkpoint later
rule cellranger_tcrgd_result:
    input:
        "results/cellranger/tcrgd/{patient}_{tissue}/.cellranger_multi.done",
    output:
        annotation="results/cellranger/ig/TCRGD/{patient}_{tissue}/all_contig_annotations.csv",
        contigs="results/cellranger/ig/TCRGD/{patient}_{tissue}/all_contig.fasta",
    params:
        annotation="results/cellranger/tcrgd/{patient}_{tissue}/outs/multi/vdj_t_gd/all_contig_annotations.csv",
        contigs="results/cellranger/tcrgd/{patient}_{tissue}/outs/multi/vdj_t_gd/all_contig.fasta",
    localrule: True
    shell:
        """
        if [ ! -f {params.annotation} ]; then
            echo "File {params.annotation} does not exist. Exiting."
            exit 1
        fi
        if [ ! -f {params.contigs} ]; then
            echo "File {params.contigs} does not exist. Exiting."
            exit 1
        fi
        cp {params.annotation} {output.annotation}
        cp {params.contigs} {output.contigs}
        """


rule cellranger_bcr_result:
    input:
        "results/cellranger/{multi}/{{patient}}_{{tissue}}/.cellranger_multi.done".format(
            multi="multi" if config["gex_vdj_combined"] else "bcr"
        ),
    output:
        annotation="results/cellranger/ig/BCR/{patient}_{tissue}/all_contig_annotations.csv",
        contigs="results/cellranger/ig/BCR/{patient}_{tissue}/all_contig.fasta",
    params:
        annotation="results/cellranger/{multi}/{{patient}}_{{tissue}}/outs/multi/vdj_b/all_contig_annotations.csv".format(
            multi="multi" if config["gex_vdj_combined"] else "bcr"
        ),
        contigs="results/cellranger/{multi}/{{patient}}_{{tissue}}/outs/multi/vdj_b/all_contig.fasta".format(
            multi="multi" if config["gex_vdj_combined"] else "bcr"
        ),
    localrule: True
    shell:
        """
        if [ ! -f {params.annotation} ]; then
            echo "File {params.annotation} does not exist. Exiting."
            exit 1
        fi
        if [ ! -f {params.contigs} ]; then
            echo "File {params.contigs} does not exist. Exiting."
            exit 1
        fi
        cp {params.annotation} {output.annotation}
        cp {params.contigs} {output.contigs}
        """


rule cellranger_tcrab_result:
    input:
        "results/cellranger/{multi}/{{patient}}_{{tissue}}/.cellranger_multi.done".format(
            multi="multi" if config["gex_vdj_combined"] else "tcrab"
        ),
    output:
        annotation="results/cellranger/ig/TCRAB/{patient}_{tissue}/all_contig_annotations.csv",
        contigs="results/cellranger/ig/TCRAB/{patient}_{tissue}/all_contig.fasta",
    params:
        annotation="results/cellranger/{multi}/{{patient}}_{{tissue}}/outs/multi/vdj_t/all_contig_annotations.csv".format(
            multi="multi" if config["gex_vdj_combined"] else "tcrab"
        ),
        contigs="results/cellranger/{multi}/{{patient}}_{{tissue}}/outs/multi/vdj_t/all_contig.fasta".format(
            multi="multi" if config["gex_vdj_combined"] else "tcrab"
        ),
    localrule: True
    shell:
        """
        if [ ! -f {params.annotation} ]; then
            echo "File {params.annotation} does not exist. Exiting."
            exit 1
        fi
        if [ ! -f {params.contigs} ]; then
            echo "File {params.contigs} does not exist. Exiting."
            exit 1
        fi
        cp {params.annotation} {output.annotation}
        cp {params.contigs} {output.contigs}
        """


rule cellranger_gex_result:
    input:
        "results/cellranger/{multi}/{{patient}}_{{tissue}}/.cellranger_multi.done".format(
            multi="multi" if config["gex_vdj_combined"] else "gex"
        ),
    output:
        counts="results/cellranger/count/{patient}_{tissue}/raw_feature_bc_matrix.h5",
        filtered="results/cellranger/count/{patient}_{tissue}/filtered_feature_bc_matrix.h5",
        summary="results/cellranger/count/{patient}_{tissue}/{patient}_{tissue}_filtered_qc_summary.csv",
        summary_raw="results/cellranger/count/{patient}_{tissue}/{patient}_{tissue}_raw_qc_summary.csv",
    params:
        raw_matrix="results/cellranger/{multi}/{{patient}}_{{tissue}}/outs/multi/count/raw_feature_bc_matrix.h5".format(
            multi="multi" if config["gex_vdj_combined"] else "gex"
        ),
        filtered_matrix="results/cellranger/{multi}/{{patient}}_{{tissue}}/outs/per_sample_outs/{{patient}}_{{tissue}}{suffix}/count/sample_filtered_feature_bc_matrix.h5".format(
            multi="multi" if config["gex_vdj_combined"] else "gex",
            suffix="" if config["gex_vdj_combined"] else "_gex",
        ),
        sample_name="{patient}_{tissue}",
        output_dir="results/cellranger/count/{patient}_{tissue}",
    threads: 4
    resources:
        mem_mb=16000,
    log:
        "logs/cellranger_qc/{patient}_{tissue}_qc_plots.log",
    conda:
        "../envs/scanpy.yaml"
    shell:
        """
        if [ ! -f {params.raw_matrix} ]; then
            echo "File {params.raw_matrix} does not exist. Exiting."
            exit 1
        fi
        if [ ! -f {params.filtered_matrix} ]; then
            echo "File {params.filtered_matrix} does not exist. Exiting."
            exit 1
        fi
        cp {params.raw_matrix} {output.counts}
        cp {params.filtered_matrix} {output.filtered}
        chmod +w {output.counts} {output.filtered}

        python workflow/scripts/CellRanger_GEX_result_plots.py \
            --raw-matrix {output.counts} \
            --filtered-matrix {output.filtered} \
            --sample-name {params.sample_name} \
            --patient {wildcards.patient} \
            --tissue {wildcards.tissue} \
            --output-dir {params.output_dir} \
            > {log} 2>&1
        """
