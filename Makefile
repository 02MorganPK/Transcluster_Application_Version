R_SCRIPT ?= Rscript

.PHONY: reproduce tables figures validate engine mobility-design clean-results

reproduce:
	$(R_SCRIPT) R/reproduce_all.R

tables:
	$(R_SCRIPT) R/reproduce_tables.R

figures: tables
	$(R_SCRIPT) R/reproduce_figures.R

validate:
	$(R_SCRIPT) R/validate_results.R

engine:
	@test -f src/simulation_engine/build.sh || { \
	  echo "The C simulation engine is not included in this repository."; \
	  echo "See the Simulation engine section of README.md."; exit 1; }
	bash src/simulation_engine/build.sh

mobility-design:
	$(R_SCRIPT) src/simulation/build_mobility_design.R

clean-results:
	rm -rf results/tables results/figures
