```mermaid
flowchart TD

    %% ---------------- INPUTS ----------------
    subgraph IN["User inputs"]
        direction LR
        GT["<b>Genotype</b><br/>PLINK .bed / .bim / .fam"]
        EX["<b>Gene expression</b><br/>Seurat / SingleCellExperiment<br/>h5ad / 10x MTX"]
        ANN["<b>Gene annotation</b> — CSV<br/>gene_id, chr, start, end, tss"]
        COV["<b>Donor covariates</b> — CSV<br/>age, sex, genoPCs, PEER"]
    end

    %% ---------------- READERS ----------------
    GT --> RG["<b>delta_from_plink</b>()<br/><i>lazy: no matrix materialised</i>"]
    EX --> RE["<b>delta_from_seurat</b>() / _sce / _h5ad / _10x"]

    RG --> GOBJ["<b>delta_genotype</b> object<br/>+ snp_info<br/>variant_id, pos,<br/>effect_allele, maf, r2"]
    RE --> CNT["counts — genes x cells<br/>raw integers, sparse"]
    RE --> CM["cell_meta<br/>donor_id, pct_mt, nCount"]

    %% ---------------- HELPERS ----------------
    CM --> HB["<b>delta_poly_basis</b>()<br/><i>orthogonal, unit per-cell SD</i>"]
    CM --> HS["<b>delta_size_factors</b>()<br/><i>full transcriptome, global</i>"]
    HB --> CTX["context — N x K"]
    HS --> OFF["offset — log s_i"]

    %% ---------------- INPUT OBJECT ----------------
    CNT --> DIN
    CM --> DIN
    CTX --> DIN
    OFF --> DIN
    DIN["<b>delta_input</b>()<br/><i>validates: raw counts, donor IDs,<br/>row/col alignment</i>"]

    DIN --> S1

    %% ---------------- CORE ----------------
    subgraph CORE["DELTA"]
        direction TB

        S1["<b>delta_stage1</b>()<br/>per-donor NB regression<br/>glmGamPoi backend"]

        S1 --> TH["<b>&Theta;</b> — K1 x D x G<br/>context coefficients"]
        S1 --> VD["<b>V_d</b> — K1 x K1 x G<br/>sampling covariance"]
        S1 --> AL["<b>&alpha;</b> — overdispersion<br/><i>two-pass pooled</i>"]

        AL -.-> VD

        TH --> NL
        VD --> NL
        NL["<b>nulllock_reml</b>()<br/>&Sigma; once per gene, under &beta;=0<br/>diag / intercept / unstructured"]

        NL --> W["<b>build_W_list</b>()<br/>W_d = inverse of &#40;&Sigma; + V_d&#41;<br/><i>locked, reused genome-wide</i>"]

        W --> S2["<b>delta_stage2</b>()<br/>GLS cis screen<br/>GEMM + Schur complement"]
        TH --> S2

        S2 --> PERM["<b>delta_permute</b>()<br/>donor&rarr;genotype shuffle<br/><i>&Sigma; needs no re-estimation</i>"]
    end

    %% ---------------- GENOTYPE ACCESS ----------------
    GOBJ --> CIS["<b>cis_dosage</b>&#40;gt, chr, start, end, donors&#41;<br/>donor x cis-block dosage"]
    ANN --> CIS
    CIS --> S2
    COV --> ZM["Zmat — donor x q<br/><i>interacted with all K1 coordinates</i>"]
    ZM --> NL
    ZM --> S2

    %% ---------------- OUTPUT ----------------
    S2 --> OUT
    PERM --> OUT
    OUT["<b>Summary statistics — one row per gene x variant x coordinate</b>"]

    OUT --> TBL["gene_id | variant_id | coordinate<br/>&#40;intercept, context_1 ... context_K&#41;<br/>beta | se | z | p_coord<br/>p_joint &#40;K1 df&#41; | p_perm &#40;gene-level&#41;<br/>n_donors | maf | sigma_coord | converged"]

    %% ---------------- DOWNSTREAM ----------------
    TBL --> D1["<b>delta_contrast</b>()<br/>&gamma;_j &minus; &gamma;_k<br/><i>valid SE from &Sigma; covariance</i>"]
    TBL --> D2["<b>SuSiE</b> fine-mapping<br/>interaction credible sets"]
    TBL --> D3["Calibration diagnostics<br/>QQ, &lambda;_GC, permutation Type I"]

    %% ---------------- STYLE ----------------
    classDef input fill:#eef4fb,stroke:#5b8db8,stroke-width:1px,color:#13293d
    classDef fn fill:#fff6e8,stroke:#d08b2c,stroke-width:1px,color:#3d2a13
    classDef data fill:#f4f4f4,stroke:#9a9a9a,stroke-width:1px,color:#2b2b2b
    classDef out fill:#eaf6ee,stroke:#4a9960,stroke-width:1.5px,color:#13301d

    class GT,EX,ANN,COV input
    class RG,RE,HB,HS,DIN,S1,NL,W,S2,PERM,CIS,D1,D2,D3 fn
    class GOBJ,CNT,CM,CTX,OFF,TH,VD,AL,ZM data
    class OUT,TBL out
```