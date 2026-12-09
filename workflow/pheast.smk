include: 'common/datasets.smk'
include: 'pheast/rules.smk'

rule all:
    default_target: True
    input:
        outputs,
