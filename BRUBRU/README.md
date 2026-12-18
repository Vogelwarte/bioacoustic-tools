<p align="center">
  <img src="images/00-cover.png" alt="BRUBRU – BirdNET Results Unlocked" width="600">
</p>

<p align="center">
  <img src="https://img.shields.io/badge/version-1.3-7a7a7a" alt="Version 1.3">
  <img src="https://img.shields.io/badge/Excel-2016%2B%20%C2%B7%20Windows%20desktop-2f5d4a" alt="Excel 2016+ Windows desktop">
  <img src="https://img.shields.io/badge/BirdNET-2.4%20%7C%203.0-2f5d4a" alt="BirdNET 2.4 and 3.0">
  <img src="https://img.shields.io/badge/built%20with-Power%20Query%20%2B%20VBA-2f5d4a" alt="Built with Power Query and VBA">
  <a href="https://opensource.org/licenses/MIT"><img src="https://img.shields.io/badge/licence-MIT-7a7a7a" alt="Licence MIT"></a>
</p>

<p align="center">
  <b>Anna Wróbel</b> · Swiss Ornithological Institute, Switzerland · Version 1.3 (17 December 2026)<br>
  <a href="mailto:anna.wrobel@alumni.uj.edu.pl">anna.wrobel@alumni.uj.edu.pl</a>
</p>

<p align="center">
  <a href="#quick-start">Quick start</a> ·
  <a href="#4-input-data--file-requirements">Input data</a> ·
  <a href="#64-exploring-dashboards">Dashboards</a> ·
  <a href="#73-if-something-goes-wrong--troubleshooting">Troubleshooting</a> ·
  <a href="#10-reference">How to cite</a>
</p>

---

## Overview

BRUBRU is an Excel-based tool for exploring and analysing BirdNET detection data. It turns a BirdNET results file into summary tables and interactive dashboards, allows you to filter detections with species-specific confidence thresholds, and plays the underlying audio recordings straight from Excel.

**What you get:**

<table>
  <tr>
    <td width="50%"><img src="images/10-top-species-dashboard.png" alt="TOP-Species dashboard with detection table and bar chart"></td>
    <td width="50%"><img src="images/11-species-per-site-dashboard.png" alt="Species-per-Site dashboard with detections per species and site"></td>
  </tr>
  <tr>
    <td align="center"><b>TOP-Species</b> — most frequently detected species</td>
    <td align="center"><b>Species-per-Site</b> — detections per species at each site</td>
  </tr>
</table>

These dashboards are just a starting point. Because BRUBRU runs in Excel, everything is customisable: once your data is loaded, you can build your own charts and pivot tables to suit your needs — it's Excel, so enjoy the flexibility.

## Quick start

1. Download the BRUBRU `.xlsm` file and save it in any folder on your computer.
2. Unblock the macros before opening the file: in Windows File Explorer, right-click the file → **Properties** → tick **Unblock** → **OK**. Excel blocks macros in files downloaded from the internet; if there is no Unblock checkbox, skip this step (see [2.1](#21-security-risk-message) for screenshots).
3. Open the file in the **desktop** version of Excel for Windows.
4. Click **Enable Content** / **Enable Editing** if prompted (see [Initial Setup](#2-initial-setup--getting-brubru-to-run) if macros are still blocked).
5. Read the **INFO-README** worksheet, then go to **Settings**.
6. Select your BirdNET results file and click the green buttons from top to bottom. Watch the status messages and follow their instructions; wait for each step to complete before moving on to the next.
7. Save your workbook when finished. Your data, thresholds and dashboards are saved with it, so each dataset needs to be loaded only once.

---

## Table of Contents

- [Overview](#overview)
- [Quick start](#quick-start)
- [1. Introduction – Meet BRUBRU](#1-introduction--meet-brubru)
- [2. Initial Setup – Getting BRUBRU to Run](#2-initial-setup--getting-brubru-to-run)
- [3. Working with Excel – Useful Tips](#3-working-with-excel--useful-tips)
- [4. Input Data – File Requirements](#4-input-data--file-requirements)
- [5. Example Datasets](#5-example-datasets)
- [6. Running your Analysis](#6-running-your-analysis)
  - [6.1 How to Get Started](#61-how-to-get-started)
  - [6.2 Settings tab – Overview](#62-settings-tab--overview)
  - [6.3 How to Interact with the Settings Tab](#63-how-to-interact-with-the-settings-tab)
    - [Loading Your DATA](#loading-your-data)
    - [Generating DASHBOARDS](#generating-dashboards)
    - [Filtering Detections by Species-Specific Confidence Thresholds](#filtering-detections-by-species-specific-confidence-thresholds)
    - [Generating DASHBOARDS from Filtered DATA](#generating-dashboards-from-filtered-data)
  - [6.4 Exploring DASHBOARDS](#64-exploring-dashboards)
- [7. Play Audio from Excel](#7-play-audio-from-excel)
- [8. Disclaimer](#8-disclaimer)
- [9. Licence](#9-licence)
- [10. Reference](#10-reference)

---

## 1. Introduction – Meet BRUBRU

### 1.1 About BRUBRU

BRUBRU is an Excel-based tool for exploring and analysing BirdNET detection data. It helps you summarise and filter detections and explore results through dynamic dashboards.

It is an automated solution built with **Power Query** (data import and processing) and **VBA** (workflow automation), operated through an interactive, button-driven interface in Excel.

### 1.2 Key features

- Import a single BirdNET results file directly into Excel (e.g. a combined selection table).
- Generate dashboards automatically for quick insights.
- View the most frequently detected species.
- Explore species occurrence across sites and dates.
- Apply species-specific confidence thresholds to filter detections.
- Play audio recordings directly from Excel to help verify detections.
- Customise data and graphical outputs.

### 1.3 Requirements

- **Microsoft Excel** 2016 or newer (**Windows desktop version**).
- **BirdNET results** exported as a Raven selection table (`.txt`) or CSV file (`.csv`). BRUBRU is compatible with BirdNET models 2.4 and 3.0 and some selected variations (see [Input Data](#4-input-data--file-requirements)).

### 1.4 Getting started

See [Quick start](#quick-start) for the first steps, and [2. Initial Setup](#2-initial-setup--getting-brubru-to-run) if Excel blocks the macros.

### 1.5 How to use

1. Start in the **Settings** tab and follow the guided workflow from top to bottom.
2. Keep table headers and tab names unchanged — BRUBRU relies on them.
3. Configure your inputs by selecting the required files as instructed.
4. Run the relevant actions by clicking the rectangular buttons in the Settings tab.
5. Review your results in the data and dashboard tabs at the bottom of Excel.
6. Customise the dashboard design as needed. Click the blue info buttons for tips.
7. Save your workbook when finished. Your data, thresholds and dashboards are saved with it, so each dataset needs to be loaded only once.
8. Refer to this manual for further guidance and troubleshooting.

### 1.6 Feedback

- Anna Wróbel, PhD — anna.wrobel@alumni.uj.edu.pl
- Gabriel Marcacci, PhD — gabriel.marcacci@vogelwarte.ch

---

## 2. Initial Setup – Getting BRUBRU to Run

BRUBRU is an `.xlsm` file that runs macros to automate tasks. On first opening, Excel may show security messages — this is normal. What to do depends on the message.

### 2.1 Security risk message

![Security risk bar: Microsoft has blocked macros from running](images/01-security-risk-blocked-macros.png)

This is the most common message for files downloaded from the internet (e.g. from GitHub, an email attachment or Teams). Windows marks such files as coming from the internet, and Excel then blocks their macros. To unblock the file:

1. Close the BRUBRU file.
2. In File Explorer, right-click the BRUBRU `.xlsm` file and select **Properties**.
3. On the **General** tab, tick **Unblock** at the bottom and click **OK**.
4. Reopen the file and click **Enable Content** and/or **Enable Editing** if prompted (see [2.2](#22-default-security-message) and [2.3](#23-default-protected-view-message)).

<table>
  <tr>
    <td width="50%"><img src="images/02-file-properties-window-1.png" alt="Right-click menu in File Explorer with Properties highlighted"></td>
    <td width="50%"><img src="images/03-file-properties-window-2.png" alt="File Properties window, General tab, with the Unblock checkbox ticked"></td>
  </tr>
  <tr>
    <td align="center">Right-click the file → <b>Properties</b></td>
    <td align="center"><b>General</b> tab → tick <b>Unblock</b> → <b>OK</b></td>
  </tr>
</table>

> **Note:** If there is no **Unblock** checkbox, the file is not marked as downloaded from the internet, and this step does not apply.

If the security risk message persists, add the file's folder as a **Trusted Location**. In the open BRUBRU file, select:

1. **File** → **Options**.
2. **Trust Center** (left panel) → **Trust Center Settings…**
3. **Trusted Locations** (left panel) → **Add new location…**
4. **Browse…**, select the folder containing BRUBRU, click **OK**.
5. Confirm the path appears in the *Path* field, then click **OK** in each open dialog to close them.
6. Save and close the file, then reopen it. Click **Enable Content** / **Enable Editing** if prompted.

### 2.2 Default security message

![Security warning bar with the Enable Content button](images/04-security-warning-enable-content.png)

- Click **Enable Content**.
- Ignore the **Check Performance** button; close that message with the **×** on the right of the message bar.

### 2.3 Default protected view message

![Protected View bar with the Enable Editing button](images/05-protected-view-enable-editing.png)

- Click **Enable Editing**.

---

## 3. Working with Excel – Useful Tips

### 3.1 Working with Worksheets

Worksheets appear as tabs along the bottom of the Excel window.

- **Open a worksheet:** click its tab (e.g. `INFO-README`, `Settings`, `TOP-Species`, `Species-per-Site`).
- **Find a worksheet:** use the arrows at the bottom left to scroll through tabs.
- **Scroll:** use the mouse wheel or scroll bars.

> **Important:** Do not rename worksheets or change cell contents unless instructed. The `INFO-README` and `Settings` worksheets are protected to prevent accidental changes.

### 3.2 Using Buttons and Input Fields

- **Select a file for import:** double-click the relevant cell, browse to the file, select it and click **Open** / **OK**.
- **Run a task:** click the relevant green rectangular button (labelled "click here") and wait for it to finish. Large datasets may take a while — don't click repeatedly.

> **Important:** If Excel shows a security warning or unexpected error, follow this manual rather than changing settings at random.

### 3.3 Saving Your Work

- Press `Ctrl+S` to save, or go to **File** → **Save** / **Save As**.
- Keep the file as an **Excel Macro-Enabled Workbook (`.xlsm`)** to preserve functionality.

---

## 4. Input Data – File Requirements

### 4.1 Input File

BRUBRU imports **one delimited text file** containing all the detections you want to analyse — typically a **combined (compiled) selection table**, in which the BirdNET results of many recordings are stored together. BRUBRU is compatible with the default outputs of BirdNET 2.4 and 3.0, and also accepts some variations of them for more flexibility (see [4.2](#42-required-columns) and [4.3](#43-optional-columns)). Supported formats:

- **BirdNET Results CSV** (`.csv`)
- **Raven selection table** (`.txt`)

**File format**

- The first line must contain the column headers.
- The separator is detected automatically from the header row: **tab**, **semicolon** or **comma** (on a tie: tab, then semicolon, then comma).
- UTF-8 encoding is expected; a byte-order mark (BOM) is handled.
- Completely empty rows (e.g. trailing blank lines) are ignored.

**Example** — a minimal input file with only the three required columns:

```
Common Name,Confidence,Begin Path
Rook,0.2726,D:\Data\Site-1-2026_20261003_072800.wav
Hooded Crow,0.9728,D:\Data\Site-1-2026_20261003_072800.wav
European Robin,0.1686,D:\Data\Site-1-2026_20261003_072800.wav
European Robin,0.2616,D:\Data\Site-1-2026_20261003_072800.wav
European Robin,0.3214,D:\Data\Site-1-2026_20261003_072800.wav
European Robin,0.4162,D:\Data\Site-1-2026_20261003_072800.wav
Rook,0.2511,D:\Data\Site-1-2026_20261003_072800.wav
```

### 4.2 Required Columns

Three columns are required. Column names are matched flexibly: case, spaces, dots, underscores and brackets are ignored (so `Begin Path`, `Begin.Path` and `begin_path` are all recognised). Recognised names are renamed to the standard name.

| Standard name | Accepted names (any case/punctuation) |
|---|---|
| `Common Name` | Common Name, Species Name, Com Name |
| `Confidence` | Confidence, Conf, Score |
| `Begin Path` | Begin Path, File, File Path, Path, Input, File Name, Begin File |

This covers, for example:

| Source | Common Name | Confidence | Begin Path |
|---|---|---|---|
| BirdNET Results CSV (model 2.4) | `Common name` | `Confidence` | `File` |
| BirdNET Results CSV (model 3.0) | `species_name` | `confidence` | `input` |
| Raven selection table | `Common Name` | `Confidence` | `Begin Path` |

If a required column is missing, BRUBRU shows an error listing the missing column(s), the detected separator and the columns it found.

### 4.3 Optional Columns

These are recognised and standardised if present, but not required:

| Standard name | Accepted names |
|---|---|
| `Scientific Name` | Scientific Name, Sci Name |
| `Species Code` | Species Code |
| `Begin Time (s)` | Begin Time (s), Begin Time, Start (s), Start Sec, Start Time, Start |
| `End Time (s)` | End Time (s), End Time, End (s), End Sec, End |

**Any other columns** are imported unchanged, so you keep any additional information in your dataset.

### 4.4 Data Processing on Import

- **Numbers:** `Confidence` and time columns accept a dot or a comma as decimal separator (`0.8211` or `0,8211`), regardless of your Windows/Excel locale. Times written as `hh:mm:ss.ff` or `mm:ss.ff` (e.g. `00:00:03.00`) are converted to seconds. Unreadable values become blank.
- **Combined species names:** names written as `Scientific name_Common name` (e.g. `Pogoniulus chrysoconus_Yellow-fronted Tinkerbird`) are split. `Common Name` keeps the part after the first `_`; the part before it goes to `Scientific Name` (a new column is added only if the file has none).
- **No-call records:** rows where `Common Name` (or, if blank, `Species Code`) is `nocall` — in any spelling such as `NoCall`, `no call`, `no_call` — are removed.

### 4.5 Extracting Site, Date and Time from Recording Filenames

BRUBRU **always** extracts the site (recorder name), date and time from the recording filename in the `Begin Path` column. Folder paths (`\` or `/`) and the file extension are ignored. Filenames should follow the pattern:

```
Site_YYYYMMDD_HHMMSS.wav
```

Example: `Site-5-2026_20260328_104852.wav`

| Field | Value |
|---|---|
| Site | `Site-5-2026` |
| Date | `2026-03-28` (YYYYMMDD) |
| Time | `10:48:52` (HHMMSS) |

Parsing rules:

- **Date** is the first `_`-separated part that is a valid `YYYYMMDD` date (years 1990–2100) followed by a valid `HHMMSS` time (hours 0–23). If no date is followed by a valid time, the first valid date is used and Time stays blank.
- **Time** is the part directly after the date. It is the **recording start time**, not the time of the detection within the recording.
- **Site** is everything before the date. The site name may contain hyphens or underscores.
- **Anything after the time is ignored**, so segmented files also work. A leading segment prefix such as `0.102_1` is removed from the site name.
- **Site is set to `Not specified`** when nothing usable comes before the date, or when no valid date is found at all. In the second case, Date and Time stay blank too. The detections are still imported.

Examples:

| Filename | Site | Date | Time | Why |
|---|---|---|---|---|
| `Site-5-2026_20260328_104852.wav` | `Site-5-2026` | 2026-03-28 | 10:48:52 | Standard pattern |
| `Forest_Plot_A_20260328_104852.wav` | `Forest_Plot_A` | 2026-03-28 | 10:48:52 | Underscores in the site name are fine |
| `0.102_1_Site-5_20250415_001702_18.00s_21.00s.wav` | `Site-5` | 2025-04-15 | 00:17:02 | Segment prefix and suffix removed |
| `Site-5_20260328.wav` | `Site-5` | 2026-03-28 | *blank* | No time part |
| `Site-5_20260328_256000.wav` | `Site-5` | 2026-03-28 | *blank* | Invalid time (hour 25) |
| `20260328_104852.wav` | `Not specified` | 2026-03-28 | 10:48:52 | Nothing before the date |
| `Site-5_2026-03-28_10-48-52.wav` | `Not specified` | *blank* | *blank* | Date not written as `YYYYMMDD` |
| `Site-5-20260328-104852.wav` | `Not specified` | *blank* | *blank* | Parts separated by `-` instead of `_` |
| `recording_007.wav` | `Not specified` | *blank* | *blank* | No date at all |

BRUBRU also adds **Hour** and **Minutes** columns from the recording start time (e.g. `10:48:52` → Hour `10`, Minutes `48`), so you can group or filter detections by time of day. They stay blank when Time is blank.

> **Important:** If your file already contains columns named `Site`, `Date`, `Time`, `Hour` or `Minutes`, they are kept, but with renamed headers — `<name> (source)`, e.g. `Site (source)` — so they don't clash with the columns BRUBRU creates. The pivot dashboards rely only on the new `Site` and `Date` columns extracted from the filenames; your original columns stay in the **DATA** tab for reference but are not used by the dashboards.

---

## 5. Example Datasets

The `Example datasets` folder contains three BirdNET outputs that you can use to test BRUBRU's functionality:

| Dataset | Location | Period |
|---|---|---|
| Alpine | Swiss Alps, 2 sites | 1–7 June 2023 (pilot) |
| Sudanian savanna | Burkina Faso, 17 recorders | 3 days, Dec 2025–Jan 2026 |
| Eurasian Scops Owl | Valais, Switzerland | April–September 2025 |

---

## 6. Running your Analysis

### 6.1 How to Get Started

Start in the **INFO-README** tab and read the introductory instructions. Then open the **Settings** tab and follow its steps from top to bottom.

<img src="images/06-info-readme-tab.png" alt="INFO-README worksheet" width="600">

### 6.2 Settings tab – Overview

<img src="images/07-settings-tab-overview.png" alt="Settings worksheet – BRUBRU Guided Workflow" width="500">

The Settings tab is divided into the following sections:

| Section | Input / status | Button |
|---|---|---|
| **1. DATA** | Orange field: *Required — BirdNET selection table file*; DATA IMPORT STATUS | FILE SELECTED? → **LOAD DATA** |
| **2. DASHBOARDS FROM DATA** | DASHBOARD STATUS | DATA LOADED? → **GENERATE DASHBOARDS** |
| **3.1. FILTER DATA — SETUP** | SPECIES TABLE STATUS | SET THRESHOLDS → **GENERATE A SPECIES LIST** |
| | *Optional — Confidence Thresholds per Species File* (cell A39); THRESHOLD FILE IMPORT STATUS | OR OPTIONALLY → **LOAD A THRESHOLD FILE** |
| **3.1. FILTER DATA — RUN** | FILTERING STATUS | THRESHOLDS READY? → **FILTER DATA** |
| **4. DASHBOARDS FROM FILTERED DATA** | DASHBOARD STATUS | DATA FILTERED? → **GENERATE DASHBOARDS** |

### 6.3 How to Interact with the Settings Tab

Work through the sections from top to bottom. Check each status message to confirm a step succeeded before moving on.

#### Loading Your DATA

1. Double-click the orange field in the **DATA** section, select your file and click **Open**. The full file path appears in the field.
2. Click the green **LOAD DATA** button and wait while BRUBRU loads the data.
3. On success, the status panel turns green and shows a short summary. Your data is now in the **DATA** tab.

> **Note:** Imported data, thresholds and dashboards are saved with the workbook. After saving, you don't need to reload the data when you reopen BRUBRU — only when you want to analyse a different or updated results file.

![Status messages after loading data](images/08-loading-data-status-messages.png)

#### Generating DASHBOARDS

1. Click the green **GENERATE DASHBOARDS** button in section 2 and wait.
2. On success, the status panel turns green.

Explore the results in the **TOP-Species** and **Species-per-Site** tabs, or continue to filtering.

#### Filtering Detections by Species-Specific Confidence Thresholds

Species-specific thresholds reduce false detections by excluding low-confidence records. Thresholds should be based on validation of BirdNET's performance per species — determined for your project or reused from studies using the same BirdNET version in the same region.

##### Preparing Your Species List and Thresholds

There are two options (section **3.1. FILTER DATA — SETUP**).

**Option 1: Generate a Species List from the Imported Data**

1. Click **GENERATE A SPECIES LIST**. The status panel turns green on success.
2. Open the **Thresholds** tab — it has one row per detected species.
3. Enter a threshold for each species you want to filter; leave blank to skip filtering that species.

<img src="images/09-thresholds-tab.png" alt="Thresholds worksheet with Common Name and Confidence columns" width="450">

> **Important:**
> - Values must be between 0 and 1 inclusive (e.g. `0.65`), using a dot (`.`) as decimal separator.
> - `1` removes all detections; `0` or blank keeps all.
> - Invalid or out-of-range values raise an error.
> - Each species must appear only once — duplicates cause an error.

**Regenerating the species list:** clicking **GENERATE A SPECIES LIST** again (e.g. after loading a new or updated dataset) updates the Thresholds tab to match the currently loaded data:

- species still detected keep their existing thresholds;
- species no longer detected are removed, together with their thresholds;
- newly detected species are added with blank thresholds.

To keep the current table and its thresholds, save a copy of the Thresholds tab to a separate file first (you can import it later via Option 2). To start fresh, select the threshold values in the Thresholds tab and delete them, or simply start with a fresh copy of the BRUBRU file.

**Option 2: Import a Threshold File**

1. In the Settings tab, double-click cell **A39** and select a `.csv`, `.txt` or `.xlsx` file. The full path appears in the field.
2. Click **LOAD A THRESHOLD FILE**. The status panel turns green on success and the thresholds appear in the **Thresholds** tab.

The file must have two columns, in this order (extra columns are ignored):

| Column | Content |
|---|---|
| `Common Name` | Species common name |
| `Confidence` | Threshold value |

> **Important:** Same rules as Option 1 — dot decimal separator, values 0–1 inclusive, blanks allowed, no duplicate species.

> **Note:** Importing a threshold file replaces the existing contents of the Thresholds tab. You can still edit the values manually afterwards.

##### Running Filtering

Click **FILTER DATA** in section **3.1. FILTER DATA — RUN**. The status panel turns green when done; filtered data is in the **DATA_Filtered** tab.

Filtering rules:

- Detections are kept only if confidence is **greater than** the threshold (equal values are removed).
- Species with blank thresholds are not filtered.
- Detections with missing confidence values are retained.

#### Generating DASHBOARDS from Filtered DATA

Click **GENERATE DASHBOARDS** in section **4. DASHBOARDS FROM FILTERED DATA**. The status panel turns green on success.

### 6.4 Exploring DASHBOARDS

BRUBRU provides two dashboard worksheets:

- **TOP-Species** — total detections per species across the selected sites and/or dates; identifies the most frequently detected species. By default, the top 30 species are displayed, but you can change this number to suit your needs: click the filter button next to `Common Name` → **Value Filters** → **Top 10…**, enter the number of species to show and click **OK**.
- **Species-per-Site** — total detections per species at each site (respecting any date filters); compares sites. Species are sorted alphabetically.

![TOP-Species dashboard with detection table and bar chart](images/10-top-species-dashboard.png)

![Species-per-Site dashboard with detections per species and site](images/11-species-per-site-dashboard.png)

> **Important:** **Data source** — cell **A1** shows whether the dashboard was built from `DATA`, `DATA_Filtered` or `EXAMPLE` data. Only one set of dashboards is shown at a time; regenerate them any time from the original-data or filtered-data button.

**Interacting with the dashboards – buttons**

- **Blue information buttons** — open help messages on using the dashboard or exporting charts.
- **Filter buttons** — grey buttons in the table filter by species (`Common Name`), `Site` and `Date`. Tick/untick checkboxes and click **OK** to update the dashboard; select **(All)** / **Select All** to show everything again.

![Filter buttons on the Species-per-Site dashboard](images/12-species-per-site-filter-buttons.png)

**Interacting with the dashboards – detection details**

- **View detection details** — double-click any count in the table to open a new **Detail** worksheet listing the source records behind that count.
- **Open audio recordings** — in the Detail worksheet, double-click a path in the `Begin Path` column, confirm with **Yes**, and the recording opens in your default audio player (the file must exist and be accessible).
- **Remove a Detail worksheet** — right-click its tab and choose **Delete**.

![Detail worksheet listing the source records behind a dashboard count](images/13-details-tab.png)

---

## 7. Play Audio from Excel

### 7.1 Set Up Audio Playback

Playback only works if the referenced audio files are accessible from your computer. If paths point to an inaccessible server or drive, update them:

- **Before import:** correct the paths in the input data.
- **After import:** in the **DATA** sheet, use **Find and Replace** on the `Begin Path` column to replace the old path prefix with the correct local or external-drive folder. This works when the folder structure is unchanged and only the beginning of the path differs.

> **Important:** Missing or inaccessible audio files only affect playback — all other features work normally.

### 7.2 Playing Audio Recordings

Playback works in **Detail**, **DATA** and **DATA_Filtered** worksheets:

1. Find the `Begin Path` column.
2. Double-click the file path of the detection.
3. Confirm that you want to open the file.
4. The recording opens in your default audio player.

> **Important:** The file must exist, be accessible, and be of a type supported by an installed audio player.

<table>
  <tr>
    <td width="50%"><img src="images/14-audio-message-box.png" alt="Message box asking to confirm opening the audio file"></td>
    <td width="50%"><img src="images/15-audio-player.png" alt="Recording opened in the default audio player"></td>
  </tr>
  <tr>
    <td align="center">Confirm opening the file</td>
    <td align="center">The recording opens in your default audio player</td>
  </tr>
</table>

### 7.3 If Something Goes Wrong – Troubleshooting

The **Settings** and **INFO-README** tabs are protected; other tabs can be edited to customise charts and dashboards. If you accidentally delete a chart or break something, the easiest fix is to download a fresh copy of BRUBRU and start again.

---

## 8. Disclaimer

BRUBRU is provided as a practical tool, and its functionality may vary depending on your Excel version and environment.

BRUBRU version 1.3 was tested on Windows 11 using Microsoft Excel for Microsoft 365 MSO (Version 2609, Build 16.0.20430.20032, 64-bit).

The tool was designed to be compatible with Excel 2016 and later desktop versions, but compatibility with all these versions has not been explicitly tested.

BRUBRU in current form does not work directly on macOS.

As a good practice, always keep a backup of your original BirdNET results and audio files.

## 9. Licence

BRUBRU — BirdNET Results Unlocked is licensed under the [MIT License](https://opensource.org/licenses/MIT) © 2026 vogelwarte.ch.

You may use, copy, modify, merge, publish, distribute, sublicense and sell copies of BRUBRU, provided the copyright and licence notice are included. BRUBRU is provided "as is", without warranty of any kind.

Earlier versions (up to 1.2) were released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and remain available under those terms.

## 10. Reference

Wróbel A. 2026. *BRUBRU: BirdNET Results Unlocked — Browse · Review · Understand.* Version 1.3. Swiss Ornithological Institute, Sempach, Switzerland.
