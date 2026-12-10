# =============================================================================
# Stage 0: record exactly what this run was asked to do.
# Writes the validated sample sheet and the fully resolved config, so every
# results folder carries its own provenance.
# =============================================================================


rule run_info:
    input:
        sheet=config["samples"],
    output:
        samples=f"{RESULTS}/run_info/samples.validated.tsv",
        config=f"{RESULTS}/run_info/config.resolved.yaml",
    params:
        # Changing any config value changes this string, which triggers a rerun.
        config_yaml=CONFIG_YAML,
        run_name=RUN,
        trios=trios(),
    log:
        f"{LOGS}/run_info.log",
    localrule: True
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/run_info.py"
