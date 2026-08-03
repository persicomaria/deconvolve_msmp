# MICROBIOME (PERSON) SPECIFIC METABOLIC POTENTIAL
Maria Persico, Eva Budinska, Katerina Sumberova
2026-08-03
> A comprehensive R workflow for individual-level and cohort-level derivation of microbiome-metabolome embeddings in healthy status and
colorectal cancer;

> [!NOTE]
> this repository is hyperlinked with **SmatGenerating** framework that is the repository explaining how to derive the S matrix dictionary of microbial programs.
> the S matrix dictionary has been modeled inspired by PRMT method from Larsen at all.
> Thanks to this modeling strategy the microbial gene content (bacterium specific) is transformed into a bacterium specific latent metabolic embeddings.
>
> For technical details see \url{https://github.com/sumberovak/SmatGenerating}


<p align="center">
  <!-- Main paper figure goes here -->
  <img src="figures/overviewEmbeddings.png" width="950"/>
</p>

# Scientific motivation

Representing metagenomic samples in a way suitable for application of sparcity based models is the methodological question that has driven the development of this repository. Microbial communities embeddings enable:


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

