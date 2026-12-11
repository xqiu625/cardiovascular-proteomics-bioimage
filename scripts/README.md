# Runnable stages

Each stage has `code/`, `submit.sh` where applicable, and `results/`. See the [current pipeline index](../docs/pipeline_index.md) and [exact reproduction commands](../docs/reproduce.md).

Stage 04 consumes Stage 01 raw QC counts; it must not consume the common Stage 02/03 embedding. Stage 06 consumes Stage 02 normalized expression and Stage 05 protein abundance. Spatial and platelet analyses use different cohorts and are independent branches.

Scientific outputs refuse replacement by default and are complete only when their completion manifest verifies. Scripts fail on missing inputs/dependencies rather than treating missing work as success. Archived pre-review results are not inputs to current scripts.
