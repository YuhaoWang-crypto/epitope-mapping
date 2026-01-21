This folder contains *example* Dockerfiles to containerize the funnel.

Because ColabFold (JAX/AlphaFold2) and AbEpiTope/DiscoTope (PyTorch Geometric) have
different CUDA/Python constraints, a practical approach is two images:

1) colabfold-gpu: runs colabfold_batch
2) inverse-gpu: runs DiscoTope-3.0 + AbEpiTope-1.0 scoring

Then orchestrate with Snakemake/Nextflow (each rule runs in its image).
