# Microbiome (Person)-Specific Metabolic Potential

## Scientific motivation

Representing metagenomic samples in a form suitable for sparsity-based modelling and microbial-community deconvolution is the methodological question that motivated this repository.

We refer to these representations as **digitalised metagenomic samples**. Each sample is represented by an *in silico* metabolic profile obtained by combining its microbial relative-abundance vector with a dictionary of organism-specific metabolic programs.

These microbial-community embeddings enable:

- characterization of metabolic heterogeneity across individuals;
- comparison of functional microbial states;
- interpretation of disease-associated metabolic programs; and
- modelling of transitions between metabolic states.

## Input-generation workflows

This repository documents two related input-generation workflows:

1. construction of a microbial-program dictionary representative of a CRC-associated microbiome cohort and its association with observed relative-abundance profiles; and
2. construction of the KEGG-derived metabolic-potential matrix used as the microbial-program dictionary in the simulation experiments.

The simulation experiments themselves are described in a separate repository. Here, the simulation branch ends with derivation of its input matrix, \(S_{\mathrm{simulation}}\).

## Workflow overview

```mermaid
flowchart TB
    subgraph DATA["1. Public compositional data"]
        A["Public CRC cohort and sample identifiers"] --> B["Species-level relative-abundance profiles"]
        B --> C["Compile species occurring in the cohort"]
    end

    subgraph MAP["2. Species-to-strain mapping"]
        C --> D["Search species against AGORA models"]
        D --> E{"Candidate strain models"}
        E -->|None| F["Leave species unmapped"]
        E -->|One| G["Accept available strain"]
        E -->|Multiple| H["Biocuration-guided selection"]
        H --> I["Select intestinally plausible strain"]
        G --> J["Curated species-to-strain mapping"]
        I --> J
        J --> K["Excel mapping table"]
    end

    subgraph BUILD["3–6. Cohort microbial-program construction"]
        K --> L["Proteome acquisition"]
        L --> M["Proteome functional annotation"]
        M --> N["KO-by-strain matrix"]
        N --> O["Metabolome matrix M"]
        O --> P["Bacterial metabolic-potential matrix S"]

        L -.-> Q["Record unavailable proteomes"]
        M -.-> R["Record failed or incomplete annotations"]
        Q --> S["Realizable set of microbial programs"]
        R --> S
        P --> S
    end

    subgraph APPLY["7. Association with cohort abundances"]
        B --> T["Read each sample abundance vector"]
        K --> U["Map observed species to curated strain identifiers"]
        T --> U

        U --> V["Mapped strain abundances"]
        S --> W["Columns actually available in S"]
        V --> X["COMMON = mapped strains ∩ columns of S"]
        W --> X

        X --> Y["Align abundance vector with matched columns of S"]
        Y --> Z["Compute target profile d = S_COMMON × a_COMMON"]
        Z --> AA["CRC target-profile matrix"]
        Z --> AB["Healthy target-profile matrix"]
    end

    subgraph KEGG["Simulation input: KEGG-derived microbial programs"]
        BA["Retrieve bacterial KEGG organism codes"] --> BB["Query KEGG genomic records"]
        BB --> BC["Retrieve KOs associated with each organism"]
        BC --> BD["Assemble organism-to-KO reference"]
        BD --> BE["Construct KO-by-organism matrix"]
        BE --> BF["Construct metabolome matrix M_simulation"]
        BF --> BG["Construct metabolic-potential matrix S_simulation"]
    end

    BG --> BH["Input microbial-program dictionary for simulation experiments"]
```

## CRC-associated cohort dictionary

The empirical workflow begins with publicly available species-level compositional profiles. Species occurring in the cohort are mapped to strain-level AGORA models. When several AGORA strains match the same species, a biocuration-guided selection procedure is used to identify the strain considered most compatible with the human intestinal environment.

The resulting Excel mapping table precedes all functional program construction. It supplies the strain identifiers used for proteome acquisition, functional annotation, KO-matrix construction, metabolome-matrix construction and, finally, construction of the bacterial metabolic-potential matrix \(S\). [See how sample abundances are associated with the realized \(S\) matrix.](#sample-to-s-association)


## KEGG-derived simulation input

The microbial-program dictionary used as input to the simulation experiments was constructed independently of the CRC-cohort biocuration workflow.

Bacterial KEGG organism codes were retrieved and used to query the genomic component of KEGG. For each organism code, the associated KEGG Orthology identifiers were collected programmatically. The resulting organism-to-KO reference was converted into a KO-by-organism matrix and processed through the same downstream matrix-construction logic used to derive the metabolome matrix and bacterial metabolic-potential matrix.

The final output of this branch is \(S_{\mathrm{simulation}}\), whose columns represent KEGG-derived microbial programs. This matrix is the input dictionary used by the simulation framework. The generation of simulated communities and the robustness experiments performed with this dictionary are outside the scope of this repository.

## Starting datasets and resources

1. **Wirbel et al. CRC cohort**  
   Wirbel J. et al. *Meta-analysis of fecal metagenomes reveals global microbial signatures that are specific for colorectal cancer.*  
   DOI: [10.1038/s41591-019-0406-6](https://doi.org/10.1038/s41591-019-0406-6)

2. **GMHI 2020 species-level abundance resource**  
   Gupta V.K. et al. *A predictive index for health status using species-level gut microbiome profiling.*  
   Repository: [GMHI_2020](https://github.com/jaeyunsung/GMHI_2020/)

3. **AGORA human gut microbial reconstructions**
   Magnúsdóttir S. et al. *Generation of genome-scale metabolic reconstructions for 773 members of the human gut microbiota.*
   DOI: [10.1038/nbt.3703](https://doi.org/10.1038/nbt.3703)
   (This release for AGORA strain-level genome-scale metabolic reconstructions were used for species-to-strain mapping in the empirical cohort workflow.)

4. **KEGG Orthology and genome annotation resource**  

   Kanehisa M. et al. KEGG as a reference resource for gene and protein annotation.
   DOI: 10.1093/nar/gkv1070
   KEGG organism identifiers and their associated KO annotations were used to construct the microbial-program dictionary supplied to the simulation experiments.

<a id="sample-to-s-association"></a>

> [!NOTE]
> Because proteome acquisition or functional annotation may fail for some selected strains, the realized \(S\) matrix can contain fewer organisms than the curated mapping table.
>
> Each observed sample is therefore associated with \(S\) using
>
> \[
> C_j =
> \{\text{mapped strains in sample }j\}
> \cap
> \{\text{columns available in }S\},
> \]
>
> followed by
>
> \[
> \mathbf d_j =
> \mathbf S_{[:,C_j]}
> \mathbf a_{[C_j,j]}.
> \]
>
> Here, \(\mathbf a_j\) is the relative-abundance vector of sample \(j\), \(C_j\) is represented by `COMMON` in the implementation, and \(\mathbf d_j\) is the resulting target metabolic profile.


## Authors

Persico, M., De Canditis, D., & Budinska, E.

Last updated: 2026-09-09

## Funding

- ONCOBIOME project
- [IB2: Integrative Bioinformatics and Biostatistics](https://bioinfo-recetox.github.io/projects/)

## Citation

If you use this repository, please cite:

Persico, M., De Canditis, D., & Budinska, E. (2026). *microbiomeDeconvolution: reference-guided reconstruction of microbial communities towards a target metabolic potential*. Zenodo. [https://doi.org/10.5281/zenodo.22546032](https://doi.org/10.5281/zenodo.22546032)

## License

MIT



