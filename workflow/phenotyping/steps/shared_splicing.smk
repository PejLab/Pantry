rule discover_splicing_clusters:
    input:
        lambda w: [path for member in groups[w.group]
                   for path in sample_inputs(interm_dir / 'splicing/{sample_id}.junc', member)],
    output:
        group_dir / '{group}/leafcutter_refined',
    params:
        rundir = lambda w: group_dir / w.group,
    shell:
        """
        printf '%s\\n' {input:q} > {params.rundir:q}/juncfiles.txt
        python3 {pantry_scripts:q}/leafcutter_cluster_regtools_py3.py \
            --juncfiles {params.rundir:q}/juncfiles.txt --rundir {params.rundir:q} --discover-only
        """

rule annotate_splicing_clusters:
    input:
        clusters = group_dir / '{group}/leafcutter_refined',
        anno = ref_anno,
    output:
        group_dir / '{group}/cluster_genes.tsv',
    resources:
        mem_mb = 32000,
    shell:
        """
        python3 {pantry_scripts:q}/assemble_bed.py splicing-cluster-genes \
            --clusters {input.clusters:q} --ref-anno {input.anno:q} --output {output:q}
        """
