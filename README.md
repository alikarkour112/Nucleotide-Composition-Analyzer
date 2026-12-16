# Nucleotide Composition Analyzer

A professional bioinformatics application for analyzing nucleotide composition in DNA and RNA sequences. The tool calculates nucleotide counts, frequencies, percentages, GC content, AT content, nucleotide skews, and GC variation across sequence regions using sliding-window analysis.

---

## 1. Overview

The Nucleotide Composition Analyzer is a Python-based bioinformatics tool developed with Streamlit.

It helps researchers, students, and bioinformatics professionals investigate nucleotide composition patterns in individual or multiple nucleotide sequences.

The application supports DNA and RNA sequence analysis and provides interactive visualizations, comparative analysis, and downloadable results.

## 2. Key Features

### 2.1 Nucleotide Composition Analysis
- Calculate the total number of A, T, G, C, and U nucleotides.
- Determine the percentage of each nucleotide.
- Calculate the relative frequency of each nucleotide.
- Identify ambiguous nucleotides.
- Identify gaps in nucleotide sequences.

### 2.2 GC and AT Analysis
- Calculate overall GC content.
- Calculate overall AT content.
- Determine the GC-to-AT ratio.
- Calculate GC skew.
- Calculate AT skew.
- Examine nucleotide distribution patterns.

### 2.3 Sliding-Window GC Analysis
- Investigate GC content across different sequence regions.
- Configure the sliding-window size.
- Adjust the step size.
- Generate GC content profiles.
- Identify regions with relatively high or low GC content.
- View GC content measurements for individual windows.

### 2.4 Comparative Sequence Analysis
- Compare GC content between multiple sequences.
- Compare AT content between sequences.
- Examine nucleotide composition differences.
- Compare sequence lengths.
- Visualize compositional differences across uploaded sequences.

### 2.5 Interactive Visualization

The application provides:
- Nucleotide composition bar charts.
- GC and AT composition charts.
- Comparative GC content charts.
- Sliding-window GC content profiles.
- Interactive data tables.

### 2.6 Data Export

Export analysis results in the following formats:

| Format | Description |
|---|---|
| CSV | Export nucleotide composition results. |
| Excel | Download organized results in multiple worksheets. |
| JSON | Export structured analysis results. |
| CSV (GC Windows) | Download individual sliding-window results. |

---

## 3. Supported File Formats

The application supports the following input formats:

| Format | File Extensions |
|---|---|
| FASTA | `.fasta`, `.fa`, `.fna`, `.fsa`, `.fas` |
| GenBank | `.gb`, `.gbk`, `.genbank` |
| EMBL | `.embl` |
| Plain Text | `.txt`, `.seq` |

Multiple files and multiple sequence records within supported sequence files can be analyzed.

Users can also paste nucleotide sequences directly into the application.

---

## 4. Installation

### Requirements

Make sure Python is installed on your computer.

Python 3.10 or later is recommended.

### Step 1: Clone the Repository

```bash
git clone https://github.com/YOUR_USERNAME/Genoweb-Tools.git
```

Navigate to the project directory:

```bash
cd Genoweb-Tools
```

### Step 2: Install Dependencies

Install the required Python libraries:

```bash
pip install -r requirements.txt
```

### Step 3: Run the Application

Execute the following command:

```bash
streamlit run nucleotide_composition_analyzer.py
```

The application will open automatically in your web browser.

If it does not open automatically, use the local URL displayed in your terminal.

---

## 5. Requirements

The application uses the following Python libraries:

| Library | Purpose |
|---|---|
| Streamlit | Application interface and interactive workflow. |
| Biopython | Biological sequence parsing and processing. |
| Pandas | Data organization and analysis. |
| Plotly | Interactive scientific visualizations. |
| OpenPyXL | Excel file generation and export. |

### requirements.txt

```text
streamlit>=1.40.0
biopython>=1.83
pandas>=2.2.0
plotly>=5.24.0
openpyxl>=3.1.0
```

---

## 6. How to Use the Application

### Step 1: Select Your Input Method

Choose one of the available options:

- Upload Sequence Files
- Paste Sequence

### Step 2: Upload Your Sequences

Upload one or multiple supported nucleotide sequence files.

Alternatively, paste a nucleotide sequence or multiple FASTA records directly into the input field.

### Step 3: Configure Analysis Parameters

Use the sidebar to configure the sliding-window analysis:

- **Sliding Window Size:** Defines the length of each analyzed sequence region.
- **Step Size:** Defines the distance between consecutive window starting positions.

The selected window size must not exceed the sequence length for sliding-window analysis to generate results.

### Step 4: Run the Analysis

Click the **Run Nucleotide Composition Analysis** button.

The application will process the input sequences and calculate the requested composition statistics.

### Step 5: Explore the Results

Navigate through the analysis tabs:

1. **Composition:** View nucleotide counts, frequencies, and percentages.
2. **GC Analysis:** Examine GC content, AT content, and nucleotide skews.
3. **Sliding Window:** Investigate local GC content variation.
4. **Sequence Comparison:** Compare nucleotide composition across sequences.
5. **Data & Export:** Review and download the analysis results.

### Step 6: Download Your Results

Choose your preferred export format and download the generated analysis files.

---

## 7. Understanding the Results

### Nucleotide Counts

The number of occurrences of each canonical nucleotide in the analyzed sequence.

### Nucleotide Percentages

The proportion of each nucleotide relative to the total number of canonical nucleotides.

### Nucleotide Frequencies

The relative abundance of each nucleotide, expressed as a decimal value.

### GC Content

The proportion of guanine and cytosine nucleotides in the sequence.

### AT Content

The proportion of adenine, thymine, and uracil nucleotides in the sequence.

### GC Skew

A measurement describing the relative difference between guanine and cytosine abundance.

### AT Skew

A measurement describing the relative difference between adenine and thymine or uracil abundance.

### Sliding-Window GC Content

Shows how GC content changes across different regions of a nucleotide sequence.

These measurements can help identify compositional variations within genomes.

---

## 8. Scientific Considerations and Limitations

- The application analyzes canonical DNA and RNA nucleotides.
- Thymine and uracil are treated as separate nucleotides.
- Ambiguous nucleotide symbols are recognized but excluded from canonical nucleotide percentages.
- Gaps are excluded from canonical nucleotide calculations.
- GC content is calculated using guanine and cytosine counts.
- AT content includes adenine, thymine, and uracil.
- GC and AT percentages use the same canonical nucleotide denominator.
- Sliding-window GC content is calculated independently for each window.
- Windows without canonical nucleotides are excluded from GC visualization.
- The tool does not perform genome annotation, gene prediction, sequence alignment, or phylogenetic analysis.

**Important:** GC and AT composition results are descriptive measurements. They should be interpreted in the context of the organism, genome type, sequence length, and biological characteristics being investigated.

---

## 9. Troubleshooting

### Problem: Unsupported File Format

**Solution:** Make sure the uploaded file uses one of the supported extensions listed in the file format section.

### Problem: Invalid Nucleotide Characters

**Solution:** Check the input sequence for unsupported characters. The application recognizes standard nucleotide symbols and IUPAC ambiguity codes.

### Problem: No Valid Sequences Found

**Solution:** Verify that the uploaded file contains readable nucleotide sequences and that the sequence records are correctly formatted.

### Problem: Sliding-Window Analysis Is Unavailable

**Solution:** Reduce the sliding-window size in the sidebar. The selected window size must be equal to or smaller than the sequence length.

### Problem: Excel Export Is Not Working

**Solution:** Make sure OpenPyXL is installed correctly by reinstalling the dependencies.

```bash
pip install --upgrade openpyxl
```

### Problem: Application Does Not Start

**Solution:** Verify that all dependencies are installed and that Streamlit is available in your active Python environment.

```bash
pip install -r requirements.txt
```

---

## 10. Project Structure

A recommended standalone project structure is:

```text
Nucleotide-Composition-Analyzer/
│
├── nucleotide_composition_analyzer.py
│
├── requirements.txt
│
├── README.md
│
└── LICENSE
```

---

## 11. Deployment

The application can be deployed online using Streamlit Community Cloud.

### Deployment Steps

1. Create a GitHub repository for the application.
2. Upload the Python script, requirements file, and README.
3. Sign in to Streamlit Community Cloud.
4. Connect your GitHub account.
5. Select the repository containing the application.
6. Specify `nucleotide_composition_analyzer.py` as the main application file.
7. Click Deploy.

Once deployment is complete, the application will be accessible through its generated public URL.

Official resources:

- Streamlit: https://streamlit.io/

---

## 12. Intended Applications

The Nucleotide Composition Analyzer can support research and educational activities involving:

- Viral genome composition analysis.
- Bacterial genome characterization.
- DNA and RNA sequence composition studies.
- Comparative genomic composition.
- GC content profiling.
- Identification of local compositional variations.
- Preliminary characterization of nucleotide sequences.

---

## 13. Version Information

| Property | Details |
|---|---|
| Platform | Genoweb Tools |
| Tool ID | 04 |
| Tool Name | Nucleotide Composition Analyzer |
| Version | 1.1.0 |
| Programming Language | Python |
| Framework | Streamlit |
| Analysis Type | Nucleotide Composition and GC Analysis |
| Input | DNA and RNA nucleotide sequences |
| Output | CSV, Excel, JSON |

---

## 14. License

This project is distributed under the MIT License.