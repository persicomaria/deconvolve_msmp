# MICROBIOME (PERSON) SPECIFIC METABOLIC POTENTIAL
Maria Persico, Eva Budinska, Katerina Sumberova
2026-08-03


> A comprehensive R workflow for individual-level and cohort-level derivation of microbiome-metabolome embeddings in healthy status and colorectal cancer; it relies on derivation of S matrix dictionary of microbial programs as prerequisite (see <a href="https://github.com/sumberovak/SmatGenerating" target="_blank"><b>SmatGenerating Repository</b></a>).

> [!NOTE]
> The S matrix dictionary of microbial programs has been modeled, inspired by the PRMT method developed by Larsen *et al*. (see <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC3348665/" target="_blank"><b>LarsenEtAll</b></a>).
> Thanks to our implementation of the PRMT method, the microbial gene content (bacterium-specific) is transformed into a bacterium-specific latent metabolic embeddings.
> The PRMT method makes a number of assumptions:
> 1. It assumes that the relative abundance of genes for a unique enzyme function in a metagenomic sequence is proportionate to the relative abundance of expressed functional proteins.
> 2. PRMT assumes the rate of a reaction is proportionate to the amount of enzyme, and not to the concentrations of reactant or product.
> 3. PRMT assumes that the gut person-specific microbiome-metabolome can be modeled as a well-mixed reaction, disregarding compartmentalization of metabolites and activities within individual bacteria.
> 4. All unique enzyme functions annotated to a set of metagenomes are compared to reference databases of enzyme reactions (KEGG) to infer the set of metabolites present.

<p align="center">
  <!-- Main paper figure goes here -->
  <img src="figures/overviewEmbeddings.png" width="950" alt="Overview of microbial embeddings workflow"/>
</p>

# Scientific motivation

Representing metagenomic samples in a way suitable for application of sparsity-based models is the methodological question that has driven the development of this repository. Microbial communities embeddings enable:

- characterization of metabolic heterogeneity across patients;
- comparison of functional microbial states;
- interpretation of disease-associated metabolic programs;
- modelling of transitions between metabolic states.


Using the **SmatGenerating** framework, microbial gene content is transformed into latent metabolic embeddings representing patient-specific metabolic programs.
see \url{https://github.com/sumberovak/SmatGenerating}.



# Dataset

This repository derive embeddings like representations for metagenomics samples belonging to the **Wirbel colorectal cancer cohort** using the framework presented at \url{https://github.com/sumberovak/SmatGenerating}.

# Repository ecosystem for the whole project
The msmp repository is part of a broader ecosystem of repositories dedicated to computational frameworks based on low-rank representation matrices to identify microbial metabolites and bacterial communities involved in colorectal cancer (CRC) initiation and progression.
The foundation of this work is the development of embedding strategies that represent microbial
community programs derived from metagenomic samples. These embeddings are inferred from
cohort studies including both healthy individuals and patients diagnosed with CRC. The msmp repository describe all the workflows and the data required to build such embeddings, once the fundamental biological question and the input data addressing this question have been identified by the user.
```mermaid
%%{init: {'themeVariables': { 'fontSize': '22px' }}}%%
flowchart LR

A["The questions we want to address:<br/>1) Which are the required changes in a healthy person's gut microbiome to become sick (CRC)?<br/>2) Can we generalise?<br/>3) Which are the metabolites involved in the trajectory toward the CRC disease?<br/>4) Which are the undetectable microbial strains that might play a functional role in the trajectory toward the CRC disease?"]

A --> B1["Identification of a good fit cohort study (criteria: compositional data and metadata available)"]

A --> B2["Identification of a good fit set of bacterial strains to be probed (criterion: metadata and supporting literature partially available)"]

B1 --> C["Definition of strains resolution strategy"]

B2 --> C["Definition of strains resolution strategy"]

C --> D["Definition of data mining strategy for getting proteomes<br/>of cohort study individuals' microbial consortia"]

D --> E["Definition of functional annotation strategy for annotation of proteomes<br/>(how to derive bags of KOs)"]

E --> F["Definition of data mining strategy to map orthology to biochemistry (KOs to CHEMICAL REACTIONS)"]

E --> G["<a href='[https://github.com/sumberovak/SmatGenerating](https://github.com/sumberovak/SmatGenerating)' target='_blank'><b>SmatGenerating Repository</b></a>"]

G --> H["Microbe specific metabolic potential<br/>Microbiome person specific metabolic potential"]

%% Custom styling to make Box A larger with extra space
style A padding:30px,stroke-width:2px
```
---

# Citation

If you use this repository, please cite
Maria Persico, Eva Budinska, Katerina Sumberova
2026-07-21
- ONCOBIOME project
- (paper reference)

---

# License
=======

