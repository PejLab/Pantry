stage = 'phenotyping'
include: 'datasets.smk'

rule all:
    default_target: True
    input:
        targets,
