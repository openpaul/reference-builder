rule write_immcantation_airr_def:
    input:
        rules.igblast_make_databases.output.DONE,
    output:
        "results/containers/immcantation_suite_4.6.0_airr.def"
    localrule: True
    shell:
        """
        set -euo pipefail
        mkdir -p results/containers
        cat > {output} << 'EOF'
Bootstrap: docker
From: immcantation/suite:4.6.0

%files
results/igblast_reference /reference/airr

%post
mkdir -p /reference/airr

%environment
# igblastn finds internal_data/ and optional_file/ under IGDATA
export IGDATA=/reference/airr/igblast
export AIRR_IGBLAST_DB=/reference/airr/igblast/database
export AIRR_GERMLINES=/reference/airr/germlines/imgt/human/vdj

%labels
Author AIRR Reference Workflow
Description Immcantation suite (igblastn, AssignGenes.py, MakeDb.py) with AIRR IGBlast reference at /reference/airr
EOF
        """


rule build_immcantation_airr_sif:
    input:
        DEF = rules.write_immcantation_airr_def.output,
    output:
        "results/containers/immcantation_suite_4.6.0_airr.sif"
    log:
        "logs/build_immcantation_airr_sif.log"
    localrule: True
    shell:
        """
        set -euo pipefail
        mkdir -p results/containers logs
        apptainer build --fakeroot {output} {input.DEF} > {log} 2>&1
        """


rule write_mixcr_airr_def:
    input:
        rules.mixcr_build_library.output.JSON,
        rules.mixcr_build_library.output.FASTA,
    output:
        "results/containers/mixcr_airr.def"
    params:
        source=config["containers"]["mixcr"].removeprefix("docker://"),
    localrule: True
    shell:
        """
        set -euo pipefail
        mkdir -p results/containers
        cat > {output} << EOF
Bootstrap: docker
From: {params.source}

%files
results/mixcr_reference /reference/mixcr

%post
mkdir -p /reference/mixcr

%environment
export MIXCR_AIRR_LIBRARY=/reference/mixcr/airr.json

%labels
Author AIRR Reference Workflow
Description MiXCR with AIRR functional IG+TCR library at /reference/mixcr/airr.json
EOF
        """


rule build_mixcr_airr_sif:
    input:
        DEF=rules.write_mixcr_airr_def.output,
    output:
        "results/containers/mixcr_airr.sif"
    log:
        "logs/build_mixcr_airr_sif.log"
    localrule: True
    shell:
        """
        set -euo pipefail
        mkdir -p results/containers logs
        apptainer build --fakeroot {output} {input.DEF} > {log} 2>&1
        """


rule write_dansdelion_airr_def:
    input:
        rules.igblast_make_databases.output.DONE,
    output:
        "resaults/containers/sc-dandelion_0.5.4_airr.def"
    params:
        source = "kt16/default/sc-dandelion:0.5.4"
    localrule: True
    shell:
        """
        set -euo pipefail
        mkdir -p results/containers
        cat > {output} << EOF
Bootstrap: library
From: {params.source}

%files
results/igblast_reference/igblast /share/database/igblast
results/igblast_reference/germlines /share/database/germlines
results/igblast_reference/blast /share/database/blast

%post
mkdir -p /share/database

%environment
export IGDATA=/share/database/igblast/
export GERMLINE=/share/database/germlines/
export BLASTDB=/share/database/blast/

%labels
Author AIRR Reference Workflow
Description sc-dandelion with AIRR functional IG+TCR reference replacing /share/database defaults
EOF
        """

rule download_dandelion_sandbox:
    output:
        directory("results/containers/sc-dandelion_base_sandbox")
    localrule: True
    shell:
        """
        set -euo pipefail
        mkdir -p results/containers
        
        # Pull the image down as an uncompressed directory.
        # Running WITHOUT --fakeroot here safely drops the bad UID/GID metadata
        apptainer build --sandbox {output} library://kt16/default/sc-dandelion:0.5.4
        """

rule write_dandelion_airr_def:
    input:
        rules.igblast_make_databases.output.DONE,
        SANDBOX = rules.download_dandelion_sandbox.output
    output:
        "results/containers/sc-dandelion_0.5.4_airr.def"
    localrule: True
    shell:
        """
        set -euo pipefail
        cat > {output} << EOF
# Bootstrap from the local sandbox directory instead of the remote library
Bootstrap: localimage
From: {input.SANDBOX}

%files
# Copy your references to a stable staging area inside /share instead of /tmp
results/igblast_reference/igblast /share/staging_igblast
results/igblast_reference/germlines /share/staging_germlines
results/igblast_reference/blast /share/staging_blast

%post
# 1. Clean out the old references completely
rm -rf /share/database/igblast
rm -rf /share/database/germlines
rm -rf /share/database/blast

# 2. Re-create the parent target directory first
mkdir -p /share/database

# 3. Move your clean reference data from staging into place
mv /share/staging_igblast /share/database/igblast
mv /share/staging_germlines /share/database/germlines
mv /share/staging_blast /share/database/blast

%environment
export IGDATA=/share/database/igblast/
export GERMLINE=/share/database/germlines/
export BLASTDB=/share/database/blast/

%labels
Author AIRR Reference Workflow
Description sc-dandelion with AIRR functional IG+TCR reference replacing /share/database defaults
EOF
        """

rule build_dandelion_airr_sif:
    input:
        DEF = rules.write_dandelion_airr_def.output,
    output:
        "results/containers/sc-dandelion_0.5.4_airr.sif"
    log:
        "logs/build_dandelion_airr_sif.log"
    localrule: True
    shell:
        """
        set -euo pipefail
        mkdir -p results/containers logs
        
        # Isolate the build using local node storage to avoid NFS issues
        NODE_LOCAL_TMP="${{TMPDIR:-/tmp}}/apptainer_build_${{RANDOM}}"
        mkdir -p "$NODE_LOCAL_TMP"
        export APPTAINER_TMPDIR="$NODE_LOCAL_TMP"
        export APPTAINER_CACHEDIR="$NODE_LOCAL_TMP"
        
        LOCAL_SIF="$NODE_LOCAL_TMP/target.sif"
        
        # Build the final SIF layer from your def file
        apptainer build --fakeroot "$LOCAL_SIF" {input.DEF} > {log} 2>&1
        
        mv "$LOCAL_SIF" {output}
        rm -rf "$NODE_LOCAL_TMP"
        """


