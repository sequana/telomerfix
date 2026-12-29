
.. image:: https://badge.fury.io/py/sequana-telomerfix.svg
     :target: https://pypi.python.org/pypi/sequana_telomerfix

.. image:: http://joss.theoj.org/papers/10.21105/joss.00352/status.svg
    :target: http://joss.theoj.org/papers/10.21105/joss.00352
    :alt: JOSS (journal of open source software) DOI

.. image:: https://github.com/sequana/telomerfix/actions/workflows/main.yml/badge.svg
   :target: https://github.com/sequana/telomerfix/actions/workflows/main.yml

.. image:: https://img.shields.io/badge/python-3.11%20%7C%203.12-blue.svg
    :target: https://pypi.python.org/pypi/sequana_telomerfix
    :alt: Python 3.11 | 3.12



This is the **telomerfix** pipeline from the `Sequana <https://sequana.readthedocs.io>`_ project

:Overview: Trim the telomeric extensions of a long-read assembly that no non-telomeric read supports
:Input: A draft assembly (FASTA) and the raw ONT reads (exactly one FastQ file; merge several runs first)
:Output: trimmed_assembly.fa, keep.bed, truncation_report.tsv, trimming_summary.tsv, summary.html
:Status: production
:Citation: Cokelaer et al, (2017), ‘Sequana’: a Set of Snakemake NGS pipelines, Journal of Open Source Software, 2(16), 352, JOSS DOI doi:10.21105/joss.00352


Installation
~~~~~~~~~~~~

sequana_telomerfix requires Python 3.11+. Install the package as follows::

    pip install sequana_telomerfix --upgrade

You will need third-party tools. Please see below for details.

Usage
~~~~~

::

    sequana_telomerfix --help
    sequana_telomerfix --input-directory DATAPATH --input-pattern reads.fastq.gz --assembly assembly.fa

Use ``--min-cov`` and ``--window`` to change how trim points are defined, and ``--skip-coverage`` to skip sequana_coverage.

This creates a directory with the pipeline and configuration file. You can then execute the pipeline::

    cd telomerfix
    sh telomerfix.sh  # for a local run

This launches a snakemake pipeline. If you are familiar with snakemake, you can
retrieve the pipeline itself and its configuration files and then execute the pipeline yourself with specific parameters::

    snakemake -s telomerfix.rules --cores 4

Or use `sequanix <https://sequana.readthedocs.io/en/main/sequanix.html>`_ interface.


Usage with apptainer / singularity
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With Apptainer, initiate the working directory as follows (images are stored in the specified directory)::

    sequana_telomerfix --input-directory DATAPATH --input-pattern reads.fastq.gz --assembly assembly.fa \
        --apptainer-prefix ~/.sequana/apptainers

and then::

    cd telomerfix
    sh telomerfix.sh

if you decide to use snakemake manually, do not forget to add apptainer options::

    snakemake -s telomerfix.rules --cores 4 --software-deployment-method apptainer --apptainer-prefix ~/.sequana/apptainers --apptainer-args "-B /home:/home"

By default, the home is already set for you. Additional binding path can be set using environment variables e.g.::

    export APPTAINER_BINDPATH=" -B /pasteur"

Requirements
~~~~~~~~~~~~

This pipeline requires the following executable(s):

- minimap2
- samtools
- bedtools
- mosdepth (for coverage reports)
- sequana and sequana_coverage
- graphviz (dot)


.. image:: https://raw.githubusercontent.com/sequana/telomerfix/main/sequana_pipelines/telomerfix/dag.png
    :alt: rulegraph of the telomerfix pipeline (dashed arrows only set the execution order)


Details
~~~~~~~~~

Long-read assemblers may extend telomeres with purely telomeric reads, which carry no positional
anchor. The pipeline removes those extensions:

#. split the raw reads into telomeric and non-telomeric reads (``sequana.telomere.TelomerFilter``)
#. locate the telomeres of the assembly (``sequana telomark``)
#. map the non-telomeric reads with minimap2 and compute the depth in the telomeric windows,
   supplementary alignments excluded
#. trim each chromosome end up to the first window of 50 bp with a mean depth of at least 1
#. run ``sequana telomark`` again, and ``sequana_coverage`` before and after trimming
   (non-telomeric reads), plus one on the input assembly with all reads

If no window of a telomeric end reaches the required depth, that end is left untrimmed and a warning is
written in ``logs/truncation/truncation.log``; check it by eye.

In ``trimmed_assembly.fa``, the contigs with telomeres come first (numbered ones in numerical order),
followed by the others. All contigs are kept.

The ``telomere_filter`` pattern only applies to the classification of the reads. The telomeres of the
assembly are located by ``sequana telomark``, which searches for the AACCCT repeat. The pipeline is
therefore meant for organisms with this repeat.

The FastQ and BAM files are removed once used. To save space, the static zoom pages of the
sequana_coverage reports are removed too (their links are dead; use the interactive viewer).
The memory-hungry mapping and coverage steps do not run at the same time.


Rules and configuration details
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Here is the `latest documented configuration file <https://raw.githubusercontent.com/sequana/telomerfix/main/sequana_pipelines/telomerfix/config.yaml>`_
to be used with the pipeline. Each rule used in the pipeline may have a section in the configuration file.

Changelog
~~~~~~~~~

========= ====================================================================
Version   Description
========= ====================================================================
0.1.0     **First release.**
========= ====================================================================


Contribute & Code of Conduct
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To contribute to this project, please take a look at the
`Contributing Guidelines <https://github.com/sequana/sequana/blob/main/CONTRIBUTING.rst>`_ first. Please note that this project is released with a
`Code of Conduct <https://github.com/sequana/sequana/blob/main/CONDUCT.md>`_. By contributing to this project, you agree to abide by its terms.
