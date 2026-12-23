"""Analysis dependencies and workflow."""
from pathlib import Path

configfile: "config/config.yaml"

stages = config["stages"]
paths = config["paths"]
helpers = sorted(str(path) for path in Path("src").glob("*.R"))


def resolved(files):
  return [
    path.format(**paths, **config["cohort_results"]) for path in files
  ]


rule all:
  input:
    sorted({
      path for stage in stages.values()
      for path in resolved(stage["outputs"])
    })


for stage_name, stage in stages.items():
  stage_data = resolved(stage["inputs"])
  rule:
    name: stage_name
    input:
      script=stage["script"],
      data=stage_data,
      code=helpers + ["config/config.yaml", "environment.yml"]
    output:
      resolved(stage["outputs"])
    threads:
      stage["threads"]
    resources:
      mem_mb=stage["mem_mb"]
    log:
      f"logfiles/{stage_name}.log"
    shell:
      "Rscript --vanilla {input.script:q} > {log:q} 2>&1"


rule diagrams:
  input:
    f"{paths['plots']}/study_flowchart.png",
    f"{paths['plots']}/graphical_abstract.png"


for number, stem in [("25", "study_flowchart"), ("26", "graphical_abstract")]:
  rule:
    name: f"diagram_{number}"
    input:
      script=next(str(path) for path in Path("scripts").glob(f"{number}_*.py")),
      settings=["environment.yml", "config/config.yaml"]
    output:
      f"{paths['plots']}/{stem}.png"
    log:
      f"logfiles/diagram_{number}.log"
    shell:
      "python {input.script:q} > {log:q} 2>&1"
