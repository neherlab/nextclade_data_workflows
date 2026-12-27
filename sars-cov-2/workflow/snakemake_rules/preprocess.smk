"""
Download and prepare workflow input data
"""


localrules:
    join_meta_nextclade,
    download_pango_alias,
    download_sequences,
    download_metadata,
    download_nextclade_tsv,
    download_clades,
    download_clade_display_names,
    download_designation_dates,
    preprocess,
    download_designations,


rule preprocess:
    input:
        sequences="data/sequences.fasta.zst",
        metadata="data/metadata.tsv.zst",
        problematic_exclude="pre-processed/problematic_exclude.txt",
        synthetic="pre-processed/synthetic.fasta",
    params:
        slack_hook=config.get("slackHook", "google.com"),
    shell:
        """
        curl -X POST -H 'Content-type: application/json' \
        --data '{{"text":"Preprocessing done"}}' \
        {params.slack_hook}
        """


rule download_sequences:
    params:
        address="s3://nextstrain-ncov-private/sequences.fasta.zst",
    output:
        "data/sequences.fasta.zst",
    shell:
        "aws s3 cp {params.address} {output}"


rule trigger_designation_date_workflow:
    output:
        "builds/designation_dates_triggered.txt",
    shell:
        """
        gh workflow run \
            ci.yaml \
            --repo corneliusroemer/pango-designation-dates \
        || true # optional step, don't fail if secrets missing
        sleep 180
        touch {output}
        """


rule download_designation_dates:
    input:
        # make dependent on synthetic sequences just to delay until action is done
        delay_sentinel="pre-processed/synthetic.fasta",
        trigger_sentinel="builds/designation_dates_triggered.txt",
    output:
        designation_dates="builds/designation_dates.tsv",
    shell:
        """
        curl https://raw.githubusercontent.com/corneliusroemer/pango-designation-dates/main/data/lineage_designation_date.csv \
            | csv2tsv > {output}
        """


rule download_metadata:
    params:
        address="s3://nextstrain-ncov-private/metadata.tsv.zst",
    output:
        metadata="data/metadata_raw.tsv.zst",
    shell:
        "aws s3 cp {params.address} {output:q}"


rule download_clade_display_names:
    output:
        "builds/clade_display_names.yml",
    params:
        source=f"https://raw.githubusercontent.com/nextstrain/ncov/{config['ncovbranch']}/defaults/clade_display_names.yml",
    shell:
        "curl {params.source} -o {output}"


rule download_clades:
    output:
        "builds/clades_nextstrain.tsv",
    params:
        source=f"https://raw.githubusercontent.com/nextstrain/ncov/{config['ncovbranch']}/defaults/clades.tsv",
    shell:
        "curl {params.source} -o {output}"


rule nextstrain_clades_to_legacy:
    input:
        clade_file="builds/clades_nextstrain.tsv",
        display_names="builds/clade_display_names.yml",
        script="scripts/rename_clades.py",
    output:
        "builds/clades_display.tsv",
    shell:
        """
        python3 {input.script} \
            --input-clade-files {input.clade_file} \
            --name-mapping {input.display_names} \
            --output-clades {output}
        """


rule download_designations:
    output:
        "pre-processed/designations.csv",
    params:
        source="https://raw.githubusercontent.com/cov-lineages/pango-designation/master/lineages.csv",
    shell:
        "curl {params.source} -o {output}"


rule download_pango_alias:
    output:
        "pre-processed/alias.json",
    params:
        source="https://raw.githubusercontent.com/cov-lineages/pango-designation/master/pango_designation/alias_key.json",
    shell:
        "curl {params.source} -o {output}"


rule nextclade_strainnames:
    input:
        "data/metadata_raw.tsv.zst",
    output:
        "pre-processed/metadata_strainnames.tsv.zst",
    shell:
        """
        zstdcat {input} | \
        tsv-select -H -f strain | \
        zstd -T4 -2  -o {output}
        """


rule pango_strain_rename:
    input:
        metadata_strainnames="pre-processed/metadata_strainnames.tsv.zst",
        pango="pre-processed/designations.csv",
        script="scripts/pango_strain_rename.py",
        exclude_strains="profiles/clades/excluded_designated_strains.txt",
    output:
        pango_designations="pre-processed/pango_designations_nextstrain_names.csv",
        pango_designated_strains="pre-processed/pango_designated_strains_nextstrain_names.txt",
    shell:
        """
        python3 {input.script} \
        --metadata-strainnames {input.metadata_strainnames} \
        --pango-in {input.pango} \
        --exclude-strains {input.exclude_strains} \
        --pango-designations {output.pango_designations} \
        --pango-designated-strains {output.pango_designated_strains} \
        2>&1
        """


rule get_designated_sequences:
    input:
        sequences="data/sequences.fasta.zst",
        pango="pre-processed/pango_designated_strains_nextstrain_names.txt",
    output:
        sequences="pre-processed/open_pango.fasta.zst",
    threads: 7
    shell:
        """
        zstdcat -T2 {input.sequences} | \
        seqkit grep -f {input.pango} | \
        zstd -c -2 -T4  >{output.sequences}
        """


rule get_designated_strains:
    input:
        sequences=rules.get_designated_sequences.output.sequences,
    output:
        strains="pre-processed/open_pango_strains.txt",
    log:
        "logs/get_designated_strains.txt",
    threads: 3
    shell:
        """
        zstdcat -T2 {input.sequences} | \
        seqkit seq -in -o {output.strains}
        """


rule get_designated_metadata:
    input:
        strains="pre-processed/open_pango_strains.txt",
        metadata="data/metadata_raw.tsv.zst",
    output:
        metadata="data/metadata.tsv.zst",
    shell:
        """
        zstdcat {input.metadata} | \
        tsv-select -H -f "strain,date,region,Nextstrain_clade,pango_lineage,clock_deviation" | \
        tsv-join -H --filter-file {input.strains} --key-fields 1 | \
        zstd -T4 -2 -o {output.metadata}
        """


rule fix_pango_lineages:
    """
    Add new column to open_pango_metadata_raw.tsv by joining designations.csv on field strain name
    """
    input:
        pango_designations="pre-processed/pango_designations_nextstrain_names.csv",
        metadata="data/metadata.tsv.zst",
        script="scripts/fix_open_pango_lineages.py",
    output:
        metadata="pre-processed/open_pango_metadata.tsv.zst",
    shell:
        """
        zstdcat {input.metadata} | \
        python3 {input.script} \
        --metadata /dev/stdin \
        --designations {input.pango_designations} \
        --output /dev/stdout | \
        zstd -T4 -2 -o {output.metadata}
        """


rule strains:
    input:
        "data/metadata.tsv.zst",
    output:
        "pre-processed/strains.txt",
    shell:
        """
        zstdcat {input.metadata} | \
        tsv-select -H -f strain > {output} 
        """


rule download_nextclade_tsv:
    output:
        "pre-processed/nextclade.tsv.zst",
    shell:
        """
        aws s3 cp s3://nextstrain-ncov-private/nextclade.tsv.zst {output}
        """


rule select_relevant_nextclade_columns:
    input:
        "pre-processed/nextclade.tsv.zst",
    output:
        "pre-processed/nextclade_relevant_columns.tsv.zst",
    shell:
        """
        zstdcat {input} | \
        tsv-select -H -f seqName,missing,alignmentStart,alignmentEnd,deletions,insertions,substitutions,nonACGTNs | \
        zstd -T4 -2 -o {output}
        """


rule select_designations:
    input:
        "pre-processed/open_pango_metadata.tsv.zst",
    output:
        "pre-processed/open_pango_designations.tsv",
    shell:
        """
        zstdcat {input} | \
        tsv-select -H -f strain,pango_designated > {output}
        """


rule join_meta_nextclade:
    input:
        open_pango_metadata=rules.select_designations.output,
        nextclade_tsv=rules.select_relevant_nextclade_columns.output,
    output:
        "pre-processed/full_sequence_details.tsv.zst",
    shell:
        """
        zstdcat {input.nextclade_tsv} \
            | tsv-join -H -f {input.open_pango_metadata} -k 1 -a 2 \
            | zstd -T4 -2 -o {output}
        """


rule lineage_stats:
    input:
        reference="references/MN908947/reference.fasta",
        meta=rules.join_meta_nextclade.output,
        script="scripts/lineage_matrix.py",
    output:
        outfile="pre-processed/pango_matrix.npz",
    shell:
        """
        zstdcat {input.meta} | \
        python3 {input.script} \
            --ref {input.reference} \
            --meta /dev/stdin \
            --out {output.outfile}
        """


rule make_synthetic_pangos:
    input:
        reference="references/MN908947/reference.fasta",
        matrix=rules.lineage_stats.output.outfile,
        alias=rules.download_pango_alias.output,
        overwrites="profiles/clades/lineage_overwrite.tsv",
        script="scripts/create_synthetic.py",
    output:
        outfile="pre-processed/synthetic.fasta",
    shell:
        """
        python3 {input.script} \
            --ref {input.reference} \
            --matrix {input.matrix} \
            --alias {input.alias} \
            --overwrites {input.overwrites} \
            --out {output.outfile}
        """
