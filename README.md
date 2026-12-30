<p align="center">
  <a href="https://github.com/persicomaria/deconvolve_FULLvignette">
    <img src="figures/msmp_logo.png" width="750" alt="msmp: microbiome specific metabolic potential"/>
  </a>
</p>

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

This repository documents two input-generation workflows:

1. construction of a microbial-program dictionary representative of a CRC-associated microbiome cohort and its association with observed relative-abundance profiles;
   
2. construction of the KEGG-derived metabolic-potential matrix used as the microbial-program dictionary in the simulation experiments. The relative-abundance profiles
here are synthetic community. The generation of synthetic communities, construction of the simulation scenarios, and evaluation criteria are described at [View manuscript v1](https://zenodo.org/records/22546032).
The implementation of the simulation experiments themselves are described in [Simulation workflow](https://github.com/persicomaria/deconvolve_FULLvignette/blob/main/docs/0_ResultsSimulation/01_Simulations.md). Here, the simulation branch ends with derivation of its input matrix,
$S_{\mathrm{simulation}}$.

## CRC-associated cohort dictionary

The empirical workflow begins with publicly available species-level compositional profiles. Species occurring in the cohort are mapped to strain-level AGORA models. When several AGORA strains match the same species, a biocuration-guided selection procedure is used to identify the strain considered most compatible with the human intestinal environment.

The resulting Excel mapping table precedes all functional program construction. It supplies the strain identifiers used for proteome acquisition, functional annotation, KO-matrix construction, metabolome-matrix construction and, finally, construction of the bacterial metabolic-potential matrix $S$. [See how sample abundances are associated with the realized $S$ matrix.](#sample-to-s-association)

```mermaid
flowchart TB
    subgraph DATA["1. Public compositional data"]
        direction TB
        A["Public CRC cohort and sample identifiers"] --> B["Species-level relative-abundance profiles"]
        B --> C["Compile species occurring in the cohort"]
    end

    subgraph MAP["2. Species-to-strain mapping"]
        direction TB
        C --> D["Search species against AGORA models"]
        D --> E{"Candidate strain models"}
        E -->|None| F["Leave species unmapped"]
        E -->|One| G["Accept available strain"]
        E -->|Multiple| H["Biocuration-guided selection"]
        H --> I["Select intestinally plausible strain"]
        G --> J["Curated species-to-strain mapping"]
        I --> J
        J --> K["Excel mapping table"]
        K -.-> DB["Optional: organize species and strains in an SQLite database"]
        EX["Optional hypothesis-testing layer: Extra taxa set"] -.-> DB
    end

    subgraph BUILD["3–6. Cohort microbial-program construction"]
        direction TB
        K --> L["Proteome acquisition"]
        DB -.-> L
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
        direction TB
        B --> T["Read each sample abundance vector"]
        K --> U["Map species to curated strain identifiers"]
        T --> U

        U --> V["Mapped strain abundances"]
        S --> W["Programs available in S"]
        V --> X["COMMON = mapped strains ∩ columns of S"]
        W --> X

        X --> Y["Align abundances with available programs"]
        Y --> Z["Compute each profile: d = S_COMMON × w_COMMON"]
        Z --> AA["CRC sample d vectors"]
        Z --> AB["Healthy sample d vectors"]

        AA --> AC["Matrix of d vectors suitable for the chosen computational experimental design"]
        AB --> AC
    end
```
## Ordered steps as described in the manuscript  
1. Obtain publicly available species-level compositional profiles for CRC and healthy samples.
2. Compile the microbial species occurring across the cohort.
3. Search for corresponding strain-level models in AGORA.
4. Resolve ambiguous species-to-strain matches through a biocuration-guided best-match strategy.
5. Export the curated species-to-strain mapping as an Excel table.
6. Use the selected strain identifiers to acquire their proteomes.
7. Functionally annotate the acquired proteomes.
8. Construct the KO-by-strain matrix.
9. Construct the metabolome matrix (M).
10. Construct the bacterial metabolic-potential matrix (S).
11. Identify the microbial programs successfully represented in the realized (S) matrix.
12. Return to the species-level relative-abundance vector for each sample (see 1.).
Translate the observed species into the curated strain identifiers using the (Excel) mapping table.
13. Compute COMMON, the intersection between the mapped strain identifiers and the columns available in (S).
14. Construct the sample-specific metabolic profile.

## Manuscript–code map and manuscript–data map according to Mermaid flowchart

1. **Public compositional data**

   1. Obtain publicly available species-level compositional profiles for CRC
      and healthy samples.
   2. Compile the microbial species occurring across the cohort.

2. **Species-to-strain mapping**

   1. Search for corresponding strain-level models in AGORA.
   2. Resolve ambiguous species-to-strain matches through a
      biocuration-guided best-match strategy.
   3. Export the curated species-to-strain mapping as an Excel table.
   4. Optionally organize the selected species, strains and Extra taxa in an
      SQLite database.

   **Associated data files:**

   - [View the AGORA773 table (sheet "Agora773 table")](Data/wirbelCohort_extras_dictionaryOfAdmissibleTaxaEdit.xlsx)
   - [View the species-to-strain mapping output](Data/wirbelCohort_strainsResolutionSent2MicrobeAnnotator_noDuplications.xlsx)

3. **Cohort microbial-program construction**

   The complete implementation is available in the
   [S-matrix-generating workflow](https://github.com/sumberovak/SmatGenerating/tree/main).

   1. **Acquire the proteomes of the selected strains.**  
      [View the proteome-acquisition workflow](https://github.com/sumberovak/SmatGenerating/tree/main/02_ProteomesDownload)  
      To get the exact proteomes used here, see [Download the archived proteomes](#download-the-proteomes).

   2. **Functionally annotate the acquired proteomes.**  
      [View the proteome-annotation workflow](https://github.com/sumberovak/SmatGenerating/tree/main/03_ProteomesAnnotation)

   3. **Construct the KO-by-strain matrix.**  
      [View the KEGG-matrix workflow](https://github.com/sumberovak/SmatGenerating/tree/main/04_KEGGmatrix)

   4. **Construct the metabolome matrix $M$.**  
      [View the metabolome-matrix workflow](https://github.com/sumberovak/SmatGenerating/tree/main/05_EMMmatrix)

   5. **Construct the bacterial metabolic-potential matrix $S$.**  
      [View the S-matrix workflow](https://github.com/sumberovak/SmatGenerating/tree/main/06_DeriveSmatrix)

   6. Identify the microbial programs successfully represented in the realized
      $S$ matrix.

   **Associated output:**

   - [View the S matrix used for CRC reconstruction](https://github.com/persicomaria/deconvolve_FULLvignette/blob/main/data/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda)

4. **Association with cohort abundances**

   1. Return to the species-level relative-abundance vector for each sample.
   2. Translate the observed species into curated strain identifiers using the
      Excel mapping table.
   3. Compute `COMMON`, the intersection between the mapped strain identifiers
      and the columns available in $S$.
   4. Construct the sample-specific metabolic profile
      $\mathbf d_j=\mathbf S_{[:,C_j]}\mathbf a_{[C_j,j]}$.
   5. Assemble the sample-specific $\mathbf d_j$ vectors into the matrix
      required by the chosen computational experimental design.

   **Association code:**

   - [View the sample-profile construction script](Scripts/derive_reorderedDF2dcvltn.R)

## KEGG-derived simulation input

The microbial-program dictionary used as input to the simulation experiments was constructed independently of the CRC-cohort biocuration workflow.

Bacterial KEGG organism codes were retrieved and used to query the genomic component of KEGG. For each organism code, the associated KEGG Orthology identifiers were collected programmatically. The resulting organism-to-KO reference was converted into a KO-by-organism matrix and processed through the same downstream matrix-construction logic used to derive the metabolome matrix and bacterial metabolic-potential matrix.

The final output of this branch is $S_{\mathrm{simulation}}$, whose columns represent KEGG-derived microbial programs. This matrix is the input dictionary used by the simulation framework. The generation of simulated communities and the robustness experiments performed with this dictionary are outside the scope of this repository.

```mermaid
flowchart TB
    A["Retrieve bacterial KEGG organism codes"] --> B["Retrieve organism-associated KOs"]
    B --> C["Construct KO-by-organism matrix"]

    D["Compile the complete KO universe"] --> E["Retrieve KEGG KO–RXN associations"]
    E --> F["Map KEGG reactions to metabolites"]
    F --> G["Construct reusable KO-to-metabolite matrix M"]

    C --> H["Combine organism KO profiles with M"]
    G --> H
    H --> I["Construct metabolic-potential matrix S_simulation"]
    I --> J["S matrix suitable as input for simulation experiments"]
```
### Manuscript–code map and manuscript–data map

1. Retrieve the list of bacterial organisms represented in KEGG, together with their three- or four-letter KEGG organism codes. See the [KEGG REST API documentation](https://www.kegg.jp/kegg/docs/keggapi.html).

2. Use each KEGG organism code to query the KEGG genomic resource and retrieve the corresponding organism-specific gene–KO associations. [View the Perl retrieval script](https://github.com/persicomaria/deconvolve_msmp/blob/main/Scripts/getKEGGurlBySpeciesAbbrWithManagementOfError.pl).

3. Manage unsuccessful or incomplete KEGG requests and retain the organism codes for which functional information was successfully retrieved. Error handling and retrieval are implemented in [`getKEGGurlBySpeciesAbbrWithManagementOfError.pl`](https://github.com/persicomaria/deconvolve_msmp/blob/main/Scripts/getKEGGurlBySpeciesAbbrWithManagementOfError.pl).

4. Parse the KEGG REST responses to obtain the KEGG Orthology identifiers associated with each successfully retrieved organism.

5. Assemble the organism-to-KO reference, in which each KEGG organism code is associated with its retrieved KO repertoire.

6. Construct the KO-by-organism matrix, whose rows represent KEGG Orthology identifiers and whose columns represent KEGG organisms.
[![DOI](https://zenodo.org/badge/DOI/10.6084/m9.figshare.33497938.svg)](https://doi.org/10.6084/m9.figshare.33497938)
7. Query KEGG KO–RXN associations for the complete KO set, independently of
   the organism-specific KO profiles.

8. Map the associated KEGG reactions to their metabolites and construct the
   reusable KO-to-metabolite matrix $M$.

9. Combine the organism-independent KO-to-metabolite matrix $M$ with the
    KO-by-organism matrix to construct the organism-specific bacterial
    metabolic-potential matrix $S_{\mathrm{simulation}}$.

10. Retain the successfully constructed columns of $S_{\mathrm{simulation}}$ as the realizable KEGG-derived microbial-program dictionary.

11. Export $S_{\mathrm{simulation}}$ as the input dictionary supplied to the simulation experiments. The generation and analysis of the simulated communities are documented in [View manuscript v1](https://zenodo.org/records/22546032).
and in [Simulation workflow](https://github.com/persicomaria/deconvolve_FULLvignette/blob/main/docs/0_ResultsSimulation/01_Simulations.md).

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
   This AGORA release was used for species-to-strain mapping in the empirical cohort workflow.

4. **KEGG Orthology and genome annotation resource**  
   Kanehisa M. et al. *KEGG as a reference resource for gene and protein annotation.*  
   DOI: [10.1093/nar/gkv1070](https://doi.org/10.1093/nar/gkv1070)  
   KEGG organism identifiers and their associated KO annotations were used to construct the microbial-program dictionary supplied to the simulation experiments.

5. **Archived proteomes of the 314 taxa in the example $S$ matrix**  
   DOI: [10.5281/zenodo.25797004](https://doi.org/10.5281/zenodo.25797004)  
   See [Download the archived proteomes](#download-the-proteomes).

<a id="download-the-proteomes"></a>

## Download the archived proteomes

The proteomes (FASTA) of the 314 taxa in the example $S$ matrix are archived on Zenodo: [10.5281/zenodo.25797004](https://doi.org/10.5281/zenodo.25797004). From the main folder of this repository, run:

```bash
bash Scripts/2_GetTheProteomes/download_proteomes.sh
```

The script downloads the archive (about 263 MB), verifies its checksum, and unpacks it into `Data/proteomes/`:

- `fasta/output.<id>.fasta`: one file per taxon;
- `proteome_manifest.tsv`: ID, taxon, number of proteins, MD5 and annotation release of each file.

It needs `bash`, `curl`, `tar` and `md5sum`. If the download is interrupted, run the script again to resume it.

> [!NOTE]
> The proteomes were downloaded from NCBI by taxonomy ID, with some from UniProt, in 2022 (291) and 2024 (23). They are archived as used, because the source databases have since changed. Some files contain proteins from several genomes of the same species.

<a id="sample-to-s-association"></a>


## Work in Progress: expansion of initial optional SQLite db design


<p align="center">
  <!-- Main paper figure goes here -->
  <img src="figures/sqliteDBoptional.png" width="950"/>
</p>


> [!NOTE]
> Because proteome acquisition or functional annotation may fail for some
> selected strains, the realized $S$ matrix can contain fewer organisms than
> the curated mapping table.
>
> Each observed sample is therefore associated with $S$ using
>
> $$
> C_j =
> \{\text{mapped strains in sample }j\}
> \cap
> \{\text{columns available in }S\},
> $$
>
> followed by
>
> $$
> \mathbf{d}_j =
> \mathbf{S}_{[:,C_j]}
> \mathbf{a}_{[C_j,j]}.
> $$
>
> Here, $\mathbf{a}_j$ is the relative-abundance vector of sample $j$,
> $C_j$ is represented by `COMMON` in the implementation, and
> $\mathbf{d}_j$ is the resulting d vector metabolic profile.
> 
## Authors

Persico, M. & Budinska, E.

Last updated: 2026-09-09

## Funding

- ONCOBIOME project
- [IB2: Integrative Bioinformatics and Biostatistics](https://bioinfo-recetox.github.io/projects/)

## Citation

If you use this repository, please cite:

Maria Persico, Daniela De Canditiis, Kateřina Šumberová, Eva Budinská (2026). *microbiomeDeconvolution: reference-guided reconstruction of microbial communities towards a target metabolic potential*. Zenodo. <https://doi.org/10.5281/zenodo.25198835>

Paper reference: manuscript submitted.

## License

MIT




