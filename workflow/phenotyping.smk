from common.provenance import record_run

include: 'common/datasets.smk'
include: 'phenotyping/rules.smk'

rule all:
    default_target: True
    input:
        outputs,

onstart:
    record_run('phenotyping')
