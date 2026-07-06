def all_dandelion_subject_files(wc):
    samples = contig_samples.filter(
        pl.col("subject") == wc.subject, pl.col("assay") == wc.assay
    )
    # dandelion files
    return expand(
        expand(
            "results/dandelion/{{assay}}/{{subject}}/{{reference}}/{patient}_{tissue}/all_contig.fasta",
            zip,
            patient=samples["patient"],
            tissue=samples["tissue"],
        ),
        assay=wc.assay,
        subject=wc.subject,
        reference=wc.reference,
    )


rule dandelion_preparation:
    input:
        annotation="results/cellranger/ig/{assay}/{patient}_{tissue}/all_contig_annotations.csv",
        contigs="results/cellranger/ig/{assay}/{patient}_{tissue}/all_contig.fasta",
    output:
        annotation="results/dandelion/{assay}/{subject}/{reference}/{patient}_{tissue}/all_contig_annotations.csv",
        contigs="results/dandelion/{assay}/{subject}/{reference}/{patient}_{tissue}/all_contig.fasta",
    localrule: True
    log:
        "logs/dandelion/{subject}/{reference}/{patient}_{tissue}_{assay}_prepare.log",
    run:
        import os

        import logging

        os.makedirs(os.path.dirname(output.annotation), exist_ok=True)
        os.makedirs(os.path.dirname(output.contigs), exist_ok=True)

        logging.basicConfig(filename=log[0], level=logging.INFO)
        logging.info(f"Symlinking {input.annotation} -> {output.annotation}")
        logging.info(f"Symlinking {input.contigs} -> {output.contigs}")

        try:
            os.symlink(os.path.abspath(input.annotation), output.annotation)
        except FileExistsError:
            logging.warning(f"Symlink {output.annotation} already exists.")

        try:
            os.symlink(os.path.abspath(input.contigs), output.contigs)
        except FileExistsError:
            logging.warning(f"Symlink {output.contigs} already exists.")


checkpoint dandelion_preprocess:
    input:
        all_dandelion_subject_files,
        container = "results/containers/sc-dandelion_0.5.4_airr.sif"
    output:
        touch(
            "results/dandelion/{assay}/{subject}/{reference}/.dandelion_preprocessed"
        ),
    params:
        chain=lambda wc: "TR" if "TCR" in wc.assay.upper() else "IG",
        folder="results/dandelion/{assay}/{subject}/{reference}/",
    container:
        lambda wc: "results/containers/sc-dandelion_0.5.4_airr.sif" if wc.reference == "custom" else config["containers"]["dandelion"] 
        #"results/containers/sc-dandelion_0.5.4_airr.sif" 
        #config['containers']['dandelion']
    threads: 8
    resources:
        mem_mb=16000,
        time="1-00:00:00",
    log:
        "logs/dandelion/{subject}/{reference}_{assay}_dandelion.log",
    shell:
        """
        # Force the environment to throttle R's multicore package
        export MC_CORES={threads}
        export OMP_NUM_THREADS={threads}
        export RECORES={threads}
        # these are the aliases from the container
        # found via: singularity inspect -r sc-dandelion_0.5.4.sif 
        # alias dandelion-preprocess='/share/dandelion_preprocess.py'
        # alias changeo-clonotypes='/share/changeo_clonotypes.py'

        mkdir -p {params.folder}

        # remove tigger folder if present
        if [ -d {params.folder}tigger ]; then 
            rm -r {params.folder}tigger; 
        fi

        # db is {wildcards.reference} if db is imgt or 
        DB="{wildcards.reference}"
        if [ "{wildcards.reference}" == "custom" ]; then
            DB="imgt" # custom reference is named imgt internally in the sif for now
        fi
        
        (cd {params.folder} &&  /share/dandelion_preprocess.py \
            --keep_trailing_hyphen_number \
            --db $DB \
            --chain {params.chain} ) &>> {log}
        """
#            --clean_output \

