
rule mlid_lca_root:
    """
    Creates a query file from a single BAM.

    Alignments to accessions not found in the acc2taxid will be dropped. Header lengths will be
    subtly "wrong" in the output file, and get patched up in `annotate` below.


    Fixes genome lengths in the query file header.

    By default, `mlid query` sums the accession lengths for a taxid when remapping. However,
    production pipeline drops unused accessions (even for used taxids), meaning that the resulting
    summed length is often wrong. This corrects the header by annotating the reference header
    entries with the corrected lengths.
    """
    input:
        bam=rules.align_merge.output.bam,
        acc2taxid=[
            config["ref"][ref]["acc2taxid"]
            for ref in config["ref"]
            if config["ref"][ref].get("acc2taxid", False)
        ],
        lengths=[
            config["ref"][ref]["lengths"]
            for ref in config["ref"]
            if config["ref"][ref].get("lengths", False)
        ],
        taxdump=config["taxdump"],
    output:
        qry="<results>/<mlid>/{sample}_{library}_{read_type_map}.taxid_1.bry.gz",
        counts="<stats>/<mlid>/{sample}_{library}_{read_type_map}.taxid_1.counts.tsv",
    log:
        "<logs>/<mlid>/{sample}_{library}_{read_type_map}.taxid_1.log",
    benchmark:
        "<benchmarks>/<mlid>/{sample}_{library}_{read_type_map}.taxid_1.jsonl"
    conda:
        urlunparse(
            baseurl._replace(path=str(Path(baseurl.path) / "envs" / "mlid.yaml"))
        )
    threads: 2
    resources:
        mem=lambda w, attempt: f"{100* attempt} GiB",
        runtime=lambda w, attempt: f"{10* attempt} h",
    params:
        remap=lambda w, input: " ".join(f"--remap-file {p}" for p in input.acc2taxid),
        # Length file columns: first column has the name (i.e. taxid), second the corrected length.
        lengths_format="name,length",
        lengths=lambda w, input: " ".join(
            f"--header-annotations {p}" for p in input.lengths
        ),
        abundance=config["mlid"]["abundance"]["params"],
        lca=config["mlid"]["lca"]["params"],
    shell:
        """
        (
            mlid query --threads {threads} {params.remap} --remap-unmapped-drop --output-format b {input.bam} \
                | mlid annotate --header-columns reference={params.lengths_format} {params.lengths} --output-format b \
                | mlid abundance --threads {threads} {params.abundance} --temp-dir {resources.tmpdir} --counts {output.counts} --output-format b \
                | mlid lca --taxdump {input.taxdump} {params.lca} --output {output.qry}
        ) 2>{log}
        """


rule mlid_lca_clade:
    """
    Creates a query file from a single BAM.

    Alignments to accessions not found in the acc2taxid will be dropped. Header lengths will be
    subtly "wrong" in the output file, and get patched up in `annotate` below.


    Fixes genome lengths in the query file header.

    By default, `mlid query` sums the accession lengths for a taxid when remapping. However,
    production pipeline drops unused accessions (even for used taxids), meaning that the resulting
    summed length is often wrong. This corrects the header by annotating the reference header
    entries with the corrected lengths.
    """
    input:
        qry=rules.mlid_lca_root.output.qry,
        acc2taxid=[
            config["ref"][ref]["acc2taxid"]
            for ref in config["ref"]
            if config["ref"][ref].get("acc2taxid", False)
        ],
        taxdump=config["taxdump"],
    output:
        qry="<results>/<mlid>/{sample}_{library}_{read_type_map}.taxid_{taxid}.bry.gz",
        counts="<stats>/<mlid>/{sample}_{library}_{read_type_map}.taxid_{taxid}.counts.tsv",
    log:
        "<logs>/<mlid>/{sample}_{library}_{read_type_map}.taxid_{taxid}.log",
    benchmark:
        "<benchmarks>/<mlid>/{sample}_{library}_{read_type_map}.taxid_{taxid}.jsonl"
    wildcard_constraints:
        taxid="|".join(config["mlid"]["clade"]),
    conda:
        urlunparse(
            baseurl._replace(path=str(Path(baseurl.path) / "envs" / "mlid.yaml"))
        )
    threads: 2
    resources:
        mem=lambda w, attempt: f"{100* attempt} GiB",
        runtime=lambda w, attempt: f"{3* attempt} h",
    params:
        filter_query=lambda w: f"""info/LCA in clade("{w.taxid}")""",
        abundance=config["mlid"]["abundance"]["params"],
        lca=config["mlid"]["lca"]["params"],
    shell:
        """
        (
            mlid view --taxdump {input.taxdump} --include {params.filter_query:q} --output-format b {input.qry} \
                | mlid abundance --threads {threads} {params.abundance} --temp-dir {resources.tmpdir} --counts {output.counts} --output-format b \
                | mlid lca --taxdump {input.taxdump} {params.lca} --output {output.qry}
        ) 2>{log}
        """


rule mlid_extract:
    """Extract global abundances to a simple TSV file for convenience."""
    input:
        qry=rules.mlid_lca_clade.output.qry,
    output:
        tsv="<results>/<mlid>/{sample}_{library}_{read_type_map}.taxid_{taxid}.tsv.gz",
    log:
        "<logs>/<mlid>/extract/{sample}_{library}_{read_type_map}.taxid_{taxid}.log",
    conda:
        urlunparse(
            baseurl._replace(path=str(Path(baseurl.path) / "envs" / "mlid.yaml"))
        )
    threads: 1
    resources:
        mem=lambda w, attempt: f"{2* attempt} GiB",
        runtime=lambda w, attempt: f"{1* attempt} h",
    params:
        format_params=lambda _: "@%{name}\t%{value}",
        format_abundance=lambda _: "#%{name}\t%{abundance}",
        format_query=lambda _: "%{name}\t%{info/PLCA}\t%{info/LCA}\t[%{ref}|%{fmt/PP}]{,}",
    shell:
        """
        (
            mlid view --elect --output-format b {input.qry} \
                | mlid extract --header-format 'parameter={params.format_params}' --header-format 'reference={params.format_abundance}' --format '{params.format_query}' --print-header --output {output.tsv}
        ) 2>{log}
        """


rule mlid_krona_extract:
    """Extract global abundances to a simple TSV file for convenience."""
    input:
        qry=rules.mlid_lca_clade.output.qry,
    output:
        tsv=temp(
            "<temp>/<mlid>/krona/{sample}_{library}_{read_type_map}.taxid_{taxid}.tsv.gz"
        ),
    log:
        "<logs>/<mlid>/krona/extract/{sample}_{library}_{read_type_map}.taxid_{taxid}.log",
    conda:
        urlunparse(
            baseurl._replace(path=str(Path(baseurl.path) / "envs" / "mlid.yaml"))
        )
    threads: 1
    resources:
        mem=lambda w, attempt: f"{2* attempt} GiB",
        runtime=lambda w, attempt: f"{10* attempt} m",
    params:
        header_format=lambda _: "%{name}\t%{abundance}",
    shell:
        "mlid extract --header-format 'reference={params.header_format}' --output {output.tsv} {input.qry} 2>{log}"


rule mlid_krona_tsv:
    """Plot global abundances as a Krona plot."""
    input:
        input=rules.mlid_krona_extract.output.tsv,
        taxdump=multiext(
            config["taxdump"],
            "nodes.dmp",
            "names.dmp",
        ),
    output:
        tsv=temp(
            "<temp>/<mlid>/krona/{sample}_{library}_{read_type_map}.taxid_{taxid}.tsv"
        ),
    log:
        "<logs>/<mlid>/krona/tsv/{sample}_{library}_{read_type_map}.taxid_{taxid}.log",
    threads: 2
    resources:
        mem=lambda w, attempt: f"{2* attempt} GiB",
        runtime=lambda w, attempt: f"{15* attempt} m",
    params:
        command="reformat2",
        extra=lambda _: "--format '{domain|acelular root|superkingdom}\t{kingdom}\t{phylum}\t{class}\t{order}\t{family}\t{genus}\t{species}' --miss-rank-repl no_rank",
    wrapper:
        "v9.4.2/bio/taxonkit"


rule mlid_krona:
    """Plot global abundances as a Krona plot."""
    input:
        tsv=rules.mlid_krona_tsv.output.tsv,
    output:
        html="<reports>/<mlid>/{sample}_{library}_{read_type_map}.taxid_{taxid}.html",
    log:
        "<logs>/<mlid>/krona/{sample}_{library}_{read_type_map}.taxid_{taxid}.log",
    conda:
        urlunparse(
            baseurl._replace(path=str(Path(baseurl.path) / "envs" / "krona.yaml"))
        )
    threads: 1
    resources:
        mem=lambda w, attempt: f"{10* attempt} GiB",
        runtime=lambda w, attempt: f"{15* attempt} m",
    shell:
        "(cut -f 2- {input} | ktImportText -n TaxID_{wildcards.taxid} -o {output.html} -) >{log} 2>&1"
