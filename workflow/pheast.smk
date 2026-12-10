from common.provenance import record_run

include: 'common/datasets.smk'
include: 'pheast/rules.smk'

rule all:
    default_target: True
    input:
        outputs,

onstart:
    record_run('pheast')
