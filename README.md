# ROS accumulation in *Pyricularia oryzae* in contact with bacteria

> **Research question:** How does contact with different bacterial species affect the accumulation of reactive oxygen species (ROS) in *Pyricularia oryzae*?

**Junior Research Lab · Dominante D4 · 2026–2027**
Team: Charlotte Muela, Florian Lambert, Coline De Riberolles, Henrik Gabrielsson
Supervisors: Lucas Bonometti, Pauline Di Vittorio
Practical course: *Plant Pathology: Fungi / Bacteria*

---

## Contents

1. [Project overview](#1-project-overview)
2. [Scientific background](#2-scientific-background)
3. [What we want to know](#3-what-we-want-to-know)
4. [Experimental design](#4-experimental-design)
5. [ROS measurement (CM-H2DCFDA)](#5-ros-measurement-cm-h2dcfda)
6. [Image processing](#6-image-processing)
7. [Statistical analysis](#7-statistical-analysis)

---

## 1. Project overview

We grow a rice pathogenic fungus, *Pyricularia oryzae* (strain **Guy11**), in contact with different bacteria on the same Petri dish, then measure whether it accumulates ROS using a fluorescent probe (**CM-H2DCFDA**). We want to find out:

- **Is there a response?** More ROS than with the fungus alone?
- **How much, and when?** Intensity and kinetics over three time points (T1, T2, T3).
- **Does it depend on the bacterium?** Comparison of 4 strains (2 *Burkholderia*, 2 *Paraburkholderia*).
- **Is it linked to growth inhibition?** Relationship between the ROS signal and colony diameter.

## 2. Scientific background

### Fungal–bacterial interactions

Fungal–bacterial interactions are widespread in natural and agricultural ecosystems and range from mutualism to strong antagonism. Three modes of direct interaction have been described (Leveau & Preston, 2008):

| Mode | Description |
|---|---|
| **Extracellular necrotrophy** | Bacteria kill fungal cells (lytic enzymes) and feed on the released nutrients. |
| **Extracellular biotrophy** | Bacteria colonise the surface of living hyphae without killing them immediately. |
| **Endocellular biotrophy** | Bacteria invade living fungal cells and multiply in the cytoplasm. |

Interactions can also be indirect (bacterium + plant + fungus), where the bacterium strengthens the plant's defences (Collinge et al., 2022).

### Why it matters: biological control

Fungal pathogens cause major crop losses, and chemical fungicides raise environmental, health and resistance concerns (Savary et al., 2019; Ahmad et al., 2024). Antagonistic bacteria are being studied as **biological control agents (BCAs)** (Jensen et al., 2016; Pent et al., 2026). Choosing them well requires understanding how the fungus responds to their contact.

| ROS level | Interpretation |
|---|---|
| Low | Normal function, controlled by antioxidant enzymes |
| Moderate, transient increase | **Signal**: the fungus perceives a threat and activates its defences |
| High, sustained accumulation | **Damage** to proteins, lipids and DNA, sometimes regulated cell death (Heller & Tudzynski, 2011; Gaspar & Pawlowska, 2022) |

### Model organism: *Pyricularia oryzae*

A filamentous ascomycete that causes blast disease in rice and other grasses, *P. oryzae* has a major economic impact (Dean et al., 2012) and is a well-established laboratory model (Baudin et al., 2024). The dark colour of the colony comes from melanin.

### Knowledge gap

Most studies only ask whether a bacterial isolate inhibits fungal growth. Pent et al. (2026) showed that both fungal and bacterial identity shape the outcome of the interaction, with strong variation between isolates. **It remains unclear whether different bacterial species lead to differences in ROS accumulation in *P. oryzae*.**

## 3. What we want to know

1. **Does contact trigger ROS at all?** Comparing with the fungus-alone control tells us whether the fungus perceives the bacterium (link to xenorecognition).
2. **How much, and when?** Magnitude and kinetics (T1, T2, T3) distinguish a moderate, transient signal (defence, signalling) from a high, sustained accumulation (oxidative damage, possibly cell death).
3. **Does it differ between bacterial species?** This is the central question, linked to Pent et al. (2026).
4. **Does it track growth inhibition?** If strong inhibition goes with strong ROS, oxidative stress becomes a candidate mechanism of antagonism, and ROS a possible **early marker** for selecting BCA candidates.

## 4. Experimental design

Each plate holds a *P. oryzae* Guy11 colony in the centre with one bacterium inoculated around it at a fixed distance. The zone between the two is the interaction zone, where ROS are measured.

### Conditions (7)

| Condition | Role |
|---|---|
| Fungus alone | Baseline (reference) |
| *E. coli* DH5α | Negative interaction control (no effect expected) |
| *Collimonas fungivorans* TER6 | Positive interaction control (known antagonist) |
| *Burkholderia* strain 1 | Test strain |
| *Burkholderia* strain 2 | Test strain |
| *Paraburkholderia* strain 1 | Test strain |
| *Paraburkholderia* strain 2 | Test strain |

Probe positive control: **H₂O₂ 2 mM** (should give a strong signal).

### Design

- **3 replicates (plates) per condition** → 21 plates (plan 1 spare plate per condition, i.e. 28).
- **3 time points**: T1 (day 4), T2 (day 8), T3 (day 12) after inoculation.
- **Incubation**: 26 °C.
- **Media**: PDA for the fungus; agar medium for the bacteria (TSA in the timeline, LBA in the materials list).

### Measured variables

- **Mean green fluorescence intensity** in hyphae of the interaction zone, background subtracted (main response).
- **Fungal colony diameter** (growth / inhibition).
- Daily visual observations (irregular margin, pigmentation, etc.).

## 5. ROS measurement (CM-H2DCFDA)

| Step | What happens |
|---|---|
| **Entry** | The colourless, non-fluorescent probe crosses the membrane. |
| **Trapping** | Esterases cleave it, so it stays inside the cell. |
| **Oxidation** | ROS oxidise it into DCF, a fluorescent molecule. |
| **Readout** | Under the fluorescence microscope, DCF emits green light. |

**The greener the signal, the more ROS.**

- Kit: CM-H2DCFDA (Thermo Fisher, 20 × 50 µg), dissolved in anhydrous DMSO and diluted in PBS pH 7.4.
- Microscope: **Optika B-510LD4** (fluorescence).

## 6. Image processing

Images are processed with a Python script (`numpy`, `pandas`, `tifffile`, `scipy`, `scikit-image`). For each field it reads the fluorescence (ROS) image and its bright-field (BF) image. It then segments the mycelium, separates thin hyphae from dense bright clumps ("blocs"), measures the green signal and writes one row per image to a results table.

### Settings

```python
BACTERIES={"FA":"Guy11 seul","B1":"P. fungorum","B2":"B. gladioli","B3":"B. plantarii","B4":"P. unamae","B5":"TER6","B6":"E. coli DH5"}
TAILLE_PIXEL_UM=None
ECHELLE=0.5
DECALAGE=(0,10)
SEUIL_BLOC=0.45
TAILLE_MIN_BLOC=0.005
SEUIL_CLASSE_BLOC=0.20
SEUIL_CLASSE_MIXTE=0.03
MYCELIUM_MIN=0.02
MOTIF=re.compile(r"^(?P<cond>[A-Za-z]+\d*)_(?P<temps>T\d)_(?P<rep>R\d)_(?P<sect>D\d)_(?P<zone>Z\d)_(?P<type>ROS|BF)$",re.I)
CLES=["bits","vert_champ","signal_mycelium","signal_hyphes","signal_bloc","vert_mycelium","fond_vert","part_hyphes","part_bloc","part_mycelium","part_artefact","classe_auto","nettete_bf","alerte"]
```

**`BACTERIES`**: the condition codes used in the file names.

| Code | Condition |
|---|---|
| FA | *P. oryzae* Guy11 alone |
| B1 | *Paraburkholderia fungorum* |
| B2 | *Burkholderia gladioli* |
| B3 | *Burkholderia plantarii* |
| B4 | *Paraburkholderia unamae* |
| B5 | *C. fungivorans* TER6 (positive control) |
| B6 | *E. coli* DH5α (negative control) |

| Parameter | Value | Role |
|---|---|---|
| `TAILLE_PIXEL_UM` | `None` | Pixel size in µm. Without it, areas are in pixels. Mean intensity does not depend on it. |
| `ECHELLE` | `0.5` | Images are resized to half size to speed up processing. |
| `DECALAGE` | `(0, 10)` | Shift (rows, columns) that aligns the BF image with the ROS image. |
| `SEUIL_BLOC` | `0.45` | Intensity threshold above which a pixel belongs to a bloc. |
| `TAILLE_MIN_BLOC` | `0.005` | Smallest bloc kept (0.5 % of the image); smaller objects are noise. |
| `SEUIL_CLASSE_BLOC` | `0.20` | Blocs > 20 % of the image → image class "bloc". |
| `SEUIL_CLASSE_MIXTE` | `0.03` | Blocs > 3 % → class "mixed"; otherwise "hyphae". |
| `MYCELIUM_MIN` | `0.02` | Mycelium < 2 % of the image → too little fungus to measure (alert). |

### File naming

Every image must follow the pattern below (case-insensitive). The ROS and BF images of one field share the same prefix, which is how they are paired.

```
B2_T1_R3_D1_Z2_ROS.tif
│  │  │  │  │  └─ type: ROS (fluorescence) or BF (bright field)
│  │  │  │  └──── zone (Z)
│  │  │  └─────── dish sector (D)
│  │  └────────── replicate = plate (R)
│  └───────────── time point (T1, T2, T3)
└──────────────── condition code
```

### Output table

| Column | Meaning |
|---|---|
| `bits` | Image bit depth (8/12/16); never mix depths, the intensity scales differ |
| `vert_champ` | Mean green over the whole field |
| `fond_vert` | Background green, outside the mycelium |
| `vert_mycelium` | Raw green in the mycelium |
| `signal_mycelium` | Green in the mycelium, background subtracted |
| `signal_hyphes` | Signal in thin hyphae only |
| `signal_bloc` | Signal in blocs only |
| `part_hyphes`, `part_bloc`, `part_mycelium`, `part_artefact` | Share of the image covered by each class |
| `classe_auto` | Automatic class (hyphae / mixed / bloc) |
| `nettete_bf` | Sharpness of the BF image (focus check) |
| `alerte` | Warnings (too little mycelium, blurry image, etc.) |

### Before the statistics

- **Response variable**: `signal_hyphes` matches the planned response (mean fluorescence in hyphae, background subtracted). Blocs can glow because of melanin autofluorescence or thickness alone.
- **Technical repeats**: sectors (D) and zones (Z) are several images of the **same plate**. Average them per plate × time point, or model them as `(1 | Plate/Image)`. The plate (R) is the experimental unit (n = 3).
- **Unique plate ID**: `R1` exists in every condition, so build `Plate = cond + "_" + rep` (e.g. `B2_R1`) before fitting the model.
- **Normalisation**: thresholds may be applied to normalised images to build masks, but intensities compared between conditions must stay on the raw scale.
- **Calibration**: set `TAILLE_PIXEL_UM` from a stage micrometer (Fiji: *Analyze > Set Scale*) to get areas in µm² and correct scale bars.

## 7. Statistical analysis

### Model

- **Fixed effects**: Condition, Time, Condition × Time interaction.
- **Random effect**: Plate (measured at T1, T2 and T3), plus Image within Plate if several pictures are taken.
- **Reference levels**: fungus alone (condition), T1 (time).
- The **plate is the experimental unit** (n = 3). Pictures from the same plate are technical repeats: average them or model them as a nested level, never count them as independent n (pseudo-replication).
