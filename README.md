# Microbiome (Person)-Specific Metabolic Potential

## Scientific motivation

This repository addresses the methodological problem of representing metagenomic samples in a form suitable for sparsity-based modelling and microbial-community deconvolution.

We refer to these representations as **digitalised metagenomic samples**. Each sample is represented by its estimated metabolic potential, obtained by combining the relative abundances of its microbial members with a dictionary of organism-specific metabolic programs.

These microbial-community embeddings enable:

* characterization of metabolic heterogeneity across individuals;
* comparison of functional microbial states;
* interpretation of disease-associated metabolic programs;
* sparse reconstruction of microbial communities;
* modelling of transitions between metabolic states.

## Empirical input-generation pipeline

### Assembly of a microbial-program dictionary representative of a CRC-associated microbiome cohort

The empirical workflow consists of the following steps:

1. Obtain publicly available species-level compositional profiles for CRC and healthy samples.
2. Compile the microbial species occurring across the cohort.
3. Search for corresponding strain-level models in AGORA.
4. Resolve ambiguous species-to-strain matches through a biocuration-guided best-match strategy.
5. Export the curated species-to-strain mapping as an Excel table.
6. Use the selected strain identifiers to acquire their proteomes.
7. Functionally annotate the acquired proteomes.
8. Construct the KO-by-strain matrix.
9. Construct the metabolome matrix \(M\).
10. Construct the bacterial metabolic-potential matrix \(S\).
11. Identify the microbial programs successfully represented in the realized \(S\) matrix.
12. Return to the species-level relative-abundance vector for each sample.
13. Translate the observed species into the curated strain identifiers using the Excel mapping table.
14. Compute `COMMON`, the intersection between the mapped strain identifiers and the columns available in \(S\).
15. Construct the sample-specific target metabolic profile.

For sample \(j\), the target metabolic profile is calculated as

$$
\mathbf d_j =
\mathbf S_{[:,C_j]}
\mathbf a_{[C_j,j]},
$$

where \(C_j\) is the set of microbial programs shared by the mapped sample composition and the successfully constructed columns of \(S\).

The `COMMON` operation is therefore a technical feasibility filter rather than a biocuration step. It retains only organisms that:

* have a curated species-to-strain mapping;
* have an available proteome;
* were successfully functionally annotated; and
* are represented by a column in the realized \(S\) matrix.

## Simulation input-generation and robustness-evaluation pipeline

The simulation workflow was designed to evaluate the reconstruction method under controlled conditions in which the ground-truth microbial composition was known.

The workflow consists of the following steps:

1. Retrieve bacterial KEGG organism identifiers.
2. Retrieve the KEGG Orthology identifiers associated with each organism.
3. Construct a KEGG-derived dictionary of organism-specific functional programs.
4. Construct the KO-by-organism matrix.
5. Construct the corresponding metabolome matrix \(M\).
6. Construct the bacterial metabolic-potential matrix \(S\).
7. Select ground-truth organisms from the complete microbial dictionary.
8. Generate simulated relative abundances for the selected organisms.
9. Combine their metabolic programs and relative abundances to generate a target metabolic profile.
10. Reconstruct the target profile under alternative admissibility scenarios:

    * ground-truth taxa only;
    * the complete microbial dictionary;
    * the complete dictionary after removal of all ground-truth taxa;
    * removal of the ground-truth taxa and organisms lying within progressively broader Euclidean-distance neighbourhoods in metabolic space.
11. Calculate the approximation error for each reconstruction.
12. Compare the reconstructed and ground-truth taxonomic compositions.
13. Record the number of replicates for which a valid reconstruction remains possible.

These experiments test whether a target metabolic state can be recovered when the taxa that generated it are absent from the admissible microbial dictionary. They therefore characterize both reconstruction robustness and taxonomic non-identifiability arising from functional redundancy.

See the associated methodological record:

[Persico, De Canditis, and Budinska — microbiomeDeconvolution](https://doi.org/10.5281/zenodo.22546032)

## Workflow overview

```mermaid
flowchart TB
    subgraph EMP["Empirical CRC-cohort workflow"]
        A["Public species-level compositional profiles"] --> B["Compile cohort species"]
        B --> C["Search species against AGORA"]
        C --> D{"Candidate strain models"}

        D -->|None| E["Leave species unmapped"]
        D -->|One| F["Accept available strain"]
        D -->|Multiple| G["Biocuration-guided strain selection"]

        G --> H["Select intestinally plausible strain"]
        F --> I["Curated species-to-strain mapping"]
        H --> I
        I --> J["Excel mapping table"]

        J --> K["Proteome acquisition"]
        K --> L["Proteome functional annotation"]
        L --> M["KO-by-strain matrix"]
        M --> N["Metabolome matrix M"]
        N --> O["Metabolic-potential matrix S"]
        O --> P["Realized microbial-program dictionary"]

        A --> Q["Read sample relative-abundance vector"]
        J --> R["Translate species into curated strain identifiers"]
        Q --> R
        R --> S["Mapped strain abundances"]

        S --> T["COMMON: mapped strains intersect columns of S"]
        P --> T
        T --> U["Align abundances with available programs"]
        U --> V["Compute target profile: d = SCOMMON × aCOMMON"]
    end

    subgraph EXTRA["Optional empirical hypothesis testing"]
        W["User-defined Extra taxa"] --> X{"Hypothesized role"}
        X -->|Native| Y["Putative physiological gut strains"]
        X -->|Perturbation| Z["Potential invading or ectopic strains"]
        Y --> AA["Initialize at zero abundance"]
        Z --> AA
        AA --> AB["Augment admissible microbial dictionary"]
    end

    P --> AB
    V --> AC["Empirical deconvolution"]
    AB --> AC
    AC --> AD["Evaluate Extra-taxon selection and inferred abundance"]

    subgraph SIM["Simulation workflow"]
        BA["Bacterial KEGG organism identifiers"] --> BB["Retrieve organism-specific KOs"]
        BB --> BC["KO-by-organism matrix"]
        BC --> BD["Metabolome matrix M"]
        BD --> BE["Simulation metabolic-potential matrix S"]
        BE --> BF["Complete microbial dictionary"]

        BF --> BG["Select ground-truth taxa"]
        BG --> BH["Simulate relative abundances"]
        BH --> BI["Generate target metabolic profile"]

        BF --> BJ{"Define admissible reconstruction dictionary"}
        BG --> BJ

        BJ -->|Ground truth only| BK["Retain generating taxa"]
        BJ -->|Complete dictionary| BL["Allow all taxa"]
        BJ -->|Remove ground truth| BM["Allow alternative taxa only"]
        BJ -->|Distance threshold| BN["Remove ground truth and metabolic neighbours"]

        BK --> BO["Reconstruct target profile"]
        BL --> BO
        BM --> BO
        BN --> BO
        BI --> BO

        BO --> BP["Calculate approximation error"]
        BO --> BQ["Compare recovered taxonomic composition"]
        BO --> BR["Record valid reconstruction count"]
    end
```

## Extra taxa

To accommodate uncertainty in the taxonomic resolution of publicly available compositional data, the empirical deconvolution workflow allows users to augment the admissible microbial dictionary with hypothesized strains.

These strains may represent:

* putative native members of an individual’s intestinal microbiota; or
* an external ecological perturbation, such as the introduction of oral-cavity-derived pathobionts into the intestinal community.

The hypothesized strains are initialized at zero relative abundance before reconstruction and are referred to as **Extra taxa**.

The algorithmic treatment of an Extra taxon can be evaluated according to:

1. whether the strain is selected by the reconstruction procedure;
2. the magnitude of the reconstructed relative abundance assigned to it; and
3. whether the resulting solution is consistent with established biological knowledge, including known CRC-associated bacterial drivers.

Failure to select an Extra taxon does not demonstrate its biological absence. It indicates only that the strain was not required to reconstruct the target metabolic profile under the tested dictionary, model and constraints.

Extra taxa are not used in the simulation experiments. In simulations, ground-truth taxa and their metabolic neighbours are instead deliberately removed from the admissible dictionary to evaluate reconstruction robustness and taxonomic non-identifiability.

## Starting datasets and resources

1. **Wirbel et al. CRC cohort**

   Wirbel J. et al. *Meta-analysis of fecal metagenomes reveals global microbial signatures that are specific for colorectal cancer.*
   DOI: [10.1038/s41591-019-0406-6](https://doi.org/10.1038/s41591-019-0406-6)

2. **GMHI 2020 species-level abundance resource**

   Gupta V.K. et al. *A predictive index for health status using species-level gut microbiome profiling.*
   Repository: [GMHI_2020](https://github.com/jaeyunsung/GMHI_2020/)

3. **AGORA**

   AGORA strain-level genome-scale metabolic reconstructions were used to map species-level compositional data to candidate microbial strains.

4. **KEGG**

   KEGG organism identifiers and organism-specific KEGG Orthology annotations were used to construct the microbial dictionary employed in the simulation experiments.

   KEGG release used in the current repository: **2023**.

## Repository organization

```text
workflows/
├── crc_cohort/
│   ├── 01_compositional_data/
│   ├── 02_species_to_strain_mapping/
│   ├── 03_proteome_acquisition/
│   ├── 04_functional_annotation/
│   ├── 05_ko_matrix/
│   ├── 06_metabolome_matrix/
│   ├── 07_metabolic_potential_matrix/
│   └── 08_sample_program_association/
│
└── simulation/
    ├── 01_kegg_organism_identifiers/
    ├── 02_organism_ko_profiles/
    ├── 03_ko_matrix/
    ├── 04_metabolome_matrix/
    ├── 05_metabolic_potential_matrix/
    ├── 06_simulated_communities/
    └── 07_robustness_experiments/
```

Code shared by the empirical and simulation workflows should be stored under `src/common/`. Workflow-specific scripts should remain under the corresponding workflow directory.

## Authors

Maria Persico
Eva Budinska

Last updated: 2026-09-09

## Funding

* ONCOBIOME project
* [IB2: Integrative Bioinformatics and Biostatistics](https://bioinfo-recetox.github.io/projects/)

## Citation

If you use this repository, please cite:

Persico, M., De Canditis, D., & Budinska, E. (2026). *microbiomeDeconvolution: reference-guided reconstruction of microbial communities towards a target metabolic potential*. Zenodo. https://doi.org/10.5281/zenodo.22546032

## License

MIT


