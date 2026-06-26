rule build_immcantation_sif:
	output:
		"results/containers/immcantation_suite_4.6.0.sif"
	params:
		source = config["containers"]["immcantation"]
	localrule: True
	shell:
		"""
		set -euo pipefail
		mkdir -p results/containers
		apptainer pull --force {output} {params.source}
		"""


rule build_dandelion_sif:
	output:
		"results/containers/sc-dandelion_0.5.4.sif"
	params:
		source = config["containers"]["dandelion"]
	localrule: True
	shell:
		"""
		set -euo pipefail
		mkdir -p results/containers
		apptainer pull --force {output} {params.source}
		"""


