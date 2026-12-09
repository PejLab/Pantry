include: 'common/datasets.smk'
include: 'phenotyping/rules.smk'

rule all:
    default_target: True
    input:
        outputs,
