#
#  This file is part of Sequana software
#
#  Copyright (c) 2016-2026 - Sequana Dev Team (https://sequana.readthedocs.io)
#
#  Distributed under the terms of the 3-clause BSD license.
#  The full license is in the LICENSE file, distributed with this software.
#
#  Website:       https://github.com/sequana/sequana
#  Documentation: http://sequana.readthedocs.io
#  Contributors:  https://github.com/sequana/sequana/graphs/contributors
##############################################################################
import os
import sys

import rich_click as click
from sequana_pipetools import SequanaManager
from sequana_pipetools.options import *

NAME = "telomerfix"

help = init_click(
    NAME,
    groups={
        "Pipeline Specific": ["--assembly", "--min-cov", "--window", "--skip-coverage"],
    },
)


@click.command(context_settings=help)
@include_options_from(ClickInputOptions, add_input_readtag=False)
@include_options_from(ClickSnakemakeOptions, working_directory=NAME)
@include_options_from(ClickSlurmOptions)
@include_options_from(ClickGeneralOptions)
@click.option(
    "--assembly",
    type=click.Path(exists=True, dir_okay=False),
    help="Draft assembly (FASTA) whose telomeric ends must be trimmed. Required.",
)
@click.option(
    "--min-cov",
    default=1.0,
    show_default=True,
    type=click.FloatRange(min=0, min_open=True),
    help="Mean depth required within a window to keep a chromosome end",
)
@click.option(
    "--window",
    default=50,
    show_default=True,
    type=click.IntRange(min=1),
    help="Window size in bp used to search for the trim points",
)
@click.option("--skip-coverage", is_flag=True, help="Do not run sequana_coverage before and after trimming")
def main(**options):
    if options["from_project"]:
        click.echo("--from-project Not yet implemented")
        sys.exit(1)

    if not options["assembly"]:
        raise click.UsageError("Missing option '--assembly'.")

    # the real stuff is here
    manager = SequanaManager(options, NAME)
    manager.setup()

    # aliases
    options = manager.options
    cfg = manager.config.config

    # fill the config file with input parameters
    cfg.input_pattern = options.input_pattern
    cfg.input_directory = os.path.abspath(options.input_directory)
    cfg.assembly = os.path.abspath(options.assembly)
    cfg.truncation.min_cov = options.min_cov
    cfg.truncation.window = options.window
    cfg.sequana_coverage.do = not options.skip_coverage

    manager.exists(cfg.input_directory)

    # finalise the command and save it; copy the snakemake. update the config
    # file and save it.
    manager.teardown()


if __name__ == "__main__":
    main()
