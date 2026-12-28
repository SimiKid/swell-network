# Shortcuts for the commands of the README. `make help` lists them.
# With another Python: make test PYTHON=~/swell-venv/bin/python
#
# There is no target for the download on purpose. Copernicus rejects parallel requests and can
# disable an account, so pipeline/01_download_data.py is only ever started by hand (see README).

PYTHON ?= .venv/bin/python

.PHONY: help venv lock hooks test lint check masks buoys events links network null-check sensitivity travel-times pipeline \
	derived-check far-sources far-direction wind-sea statistics centrality null-models richer-null-models communities source-maps robustness spreading validation time-slices el-nino geography el-nino-sources el-nino-swell far-slices analysis \
	east-australia validation-south extras report video-films video-deck video-script

help:  ## list the targets
	@awk -F ':.*## ' '/^[a-z-]+:.*## / {printf "  %-14s %s\n", $$1, $$2}' $(MAKEFILE_LIST)

venv:  ## create .venv with the pinned packages and ruff
	python3 -m venv .venv
	.venv/bin/pip install -r requirements-lock.txt -r requirements-dev.txt

lock:  ## rewrite requirements-lock.txt from the packages in .venv, after adding a dependency
	@{ grep '^#' requirements-lock.txt; $(PYTHON) -m pip freeze --exclude ruff; } > requirements-lock.tmp
	@mv requirements-lock.tmp requirements-lock.txt
	@git diff --stat -- requirements-lock.txt

hooks:  ## install the pre-commit checks into this clone (needs pre-commit, see CONTRIBUTING.md)
	pre-commit install

test:  ## run the tests (no downloaded data needed)
	$(PYTHON) -m pytest

lint:  ## check the code with ruff
	$(PYTHON) -m ruff check .

check: lint test  ## lint and tests, as on GitHub

masks:  ## step 02: masks and node list
	$(PYTHON) pipeline/02_build_masks.py

buoys:  ## step 03: cleaned buoys
	$(PYTHON) pipeline/03_clean_buoys.py

events:  ## step 04: swell events
	$(PYTHON) pipeline/04_build_events.py

links:  ## step 05: links and their significance (the long step)
	$(PYTHON) pipeline/05_build_links.py

network:  ## step 06: filters and network
	$(PYTHON) pipeline/06_filter_network.py

statistics:  ## step 07: statistical properties of the network
	$(PYTHON) pipeline/07_network_statistics.py

centrality:  ## step 08: sources, sinks and corridors
	$(PYTHON) pipeline/08_centrality.py

null-models:  ## step 09: the network against three null models
	$(PYTHON) pipeline/09_null_models.py

richer-null-models:  ## step 09b: random networks that keep one more property at a time
	$(PYTHON) pipeline/09b_richer_null_models.py

communities:  ## step 10: swell basins
	$(PYTHON) pipeline/10_communities.py

source-maps:  ## step 11: sources of four coasts
	$(PYTHON) pipeline/11_source_maps.py

robustness:  ## step 12: removal of nodes, breakdown of the backbone, supply of the coasts
	$(PYTHON) pipeline/12_robustness.py

spreading:  ## step 13: chains of edges, best spreaders, homophily
	$(PYTHON) pipeline/13_spreading.py

validation:  ## step 14: simulated swell, ERA5, events and edges against the buoys
	$(PYTHON) pipeline/14_validation.py

time-slices:  ## step 15: the network by season and by El Niño state
	$(PYTHON) pipeline/15_time_slices.py

el-nino:  ## step 16: the in-strength per year against the strength of El Niño
	$(PYTHON) pipeline/16_el_nino.py

geography:  ## step 17: a network drawn from the map alone, against the real one
	$(PYTHON) pipeline/17_geography_network.py

el-nino-sources:  ## step 18: the in-strength of the tropics by the band of its sources against El Niño
	$(PYTHON) pipeline/18_el_nino_sources.py

el-nino-swell:  ## step 19: the swell energy from the north and from the south against El Niño, needs the download 01b
	$(PYTHON) pipeline/19_el_nino_swell.py

analysis:  ## all steps from 07 on that need no further download, in order; they need the network of step 06
	$(PYTHON) pipeline/07_network_statistics.py
	$(PYTHON) pipeline/08_centrality.py
	$(PYTHON) pipeline/09_null_models.py
	$(PYTHON) pipeline/09b_richer_null_models.py
	$(PYTHON) pipeline/10_communities.py
	$(PYTHON) pipeline/11_source_maps.py
	$(PYTHON) pipeline/11b_east_australia.py
	$(PYTHON) pipeline/ext_wind_sea.py
	$(PYTHON) pipeline/11c_travel_times.py
	$(PYTHON) pipeline/12_robustness.py
	$(PYTHON) pipeline/13_spreading.py
	$(PYTHON) pipeline/14_validation.py
	$(PYTHON) pipeline/15_time_slices.py
	$(PYTHON) pipeline/16_el_nino.py
	$(PYTHON) pipeline/17_geography_network.py
	$(PYTHON) pipeline/18_el_nino_sources.py
	$(PYTHON) pipeline/ext_far_sources.py
	$(PYTHON) pipeline/ext_far_slices.py

extras:  ## after analysis: the hour of step 06b, and the steps that need the downloads 01b and 01c
	$(PYTHON) pipeline/06b_sensitivity.py
	$(PYTHON) pipeline/14b_validation_south.py
	$(PYTHON) pipeline/ext_far_direction.py
	$(PYTHON) pipeline/19_el_nino_swell.py

null-check:  ## step 05b, optional: the chance model with shifts inside the year
	$(PYTHON) pipeline/05b_check_null.py

sensitivity:  ## step 06b, optional: the answers with other constants, takes about an hour
	$(PYTHON) pipeline/06b_sensitivity.py

east-australia:  ## step 11b, optional: why eastern Australia has so few sources
	$(PYTHON) pipeline/11b_east_australia.py

validation-south:  ## step 14b, optional: ERA5, events and edges against southern buoys; needs 01c
	$(PYTHON) pipeline/14b_validation_south.py

travel-times:  ## step 11c, optional: why the travel times are short; needs wind-sea
	$(PYTHON) pipeline/11c_travel_times.py

far-sources:  ## extension: far sources of five coasts from the wave period
	$(PYTHON) pipeline/ext_far_sources.py

far-direction:  ## extension: direction filter of the far sources; needs 01b and far-sources
	$(PYTHON) pipeline/ext_far_direction.py

far-slices:  ## extension: the far sources by season and by El Niño state
	$(PYTHON) pipeline/ext_far_slices.py

wind-sea:  ## extension: local events and the wind-sea check of the edges
	$(PYTHON) pipeline/ext_wind_sea.py

report:  ## the report as a PDF, report/swell_network_report.pdf; needs tectonic or latexmk
	cd report && if command -v tectonic > /dev/null; then tectonic main.tex; else latexmk -pdf -interaction=nonstopmode main.tex; fi
	cp report/main.pdf report/swell_network_report.pdf

video-films:  ## the films of the video in 4K, takes several hours; needs ffmpeg and all data
	$(PYTHON) report/video/film/film.py --all

video-deck:  ## the slides of the repository with one film per slide; needs video-films
	$(PYTHON) report/video/film/deck.py --small

video-script:  ## the script of the video as a PDF; needs video-films, and tectonic or latexmk
	$(PYTHON) report/video/film/script_pdf.py

derived-check:  ## compare events.nc, links.nc and network.nc with results/derived_files.csv
	$(PYTHON) pipeline/check_derived.py

pipeline:  ## steps 02 to 06 in order, without the download
	$(PYTHON) pipeline/02_build_masks.py
	$(PYTHON) pipeline/03_clean_buoys.py
	$(PYTHON) pipeline/04_build_events.py
	$(PYTHON) pipeline/05_build_links.py
	$(PYTHON) pipeline/06_filter_network.py
