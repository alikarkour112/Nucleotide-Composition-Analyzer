
"""
Genoweb Tools
Tool 04: Nucleotide Composition Analyzer
Version: 1.1.0

Features:
- Nucleotide counts, frequencies and percentages
- GC and AT content
- GC/AT ratio
- GC and AT skew
- Sliding-window GC analysis
- Multiple sequence comparison
- FASTA, GenBank, EMBL and plain-text input
- CSV, Excel and JSON exports
"""

# ============================================================
# 1. IMPORTS AND CONFIGURATION
# ============================================================

import io
import json
import re
from collections import Counter

import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from Bio import SeqIO


APP_NAME = "Nucleotide Composition Analyzer"
APP_VERSION = "1.1.0"

NUCLEOTIDES = ["A", "T", "G", "C", "U"]

AMBIGUOUS_SYMBOLS = set("RYSWKMBDHVN")

VALID_SYMBOLS = (
    set(NUCLEOTIDES)
    | AMBIGUOUS_SYMBOLS
    | {"-", "."}
)

COLORS = {
    "A": "#2563EB",
    "T": "#14B8A6",
    "G": "#F59E0B",
    "C": "#8B5CF6",
    "U": "#EC4899",
}


# ============================================================
# 2. PAGE SETTINGS
# ============================================================

st.set_page_config(
    page_title=APP_NAME,
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)


# ============================================================
# 3. CUSTOM CSS
# ============================================================

st.markdown(
    """
    <style>

    @import url(
        'https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&display=swap'
    );

    html, body, [class*="css"] {
        font-family: 'Inter', sans-serif;
    }

    .stApp {
        background-color: #F4F7FB;
        color: #243447;
    }

    /* Sidebar */

    [data-testid="stSidebar"] {
        background-color: #102A43;
    }

    [data-testid="stSidebar"] * {
        color: #FFFFFF !important;
    }

    [data-testid="stSidebar"] hr {
        border-color: #486581;
    }

    /* =====================================================
       FIX: NUMBER INPUT TEXT AND CONTROL COLORS
       ===================================================== */

    [data-testid="stSidebar"]
    [data-testid="stNumberInput"] input {

        color: #000000 !important;
        background-color: #FFFFFF !important;

        -webkit-text-fill-color: #000000 !important;

        font-weight: 600 !important;
        caret-color: #000000 !important;
    }

    [data-testid="stSidebar"]
    [data-testid="stNumberInput"] button {

        color: #000000 !important;
        background-color: #F1F5F9 !important;

        border-color: #D9E2EC !important;
    }

    [data-testid="stSidebar"]
    [data-testid="stNumberInput"] button svg {

        color: #000000 !important;
        fill: none !important;
        stroke: #000000 !important;
    }

    [data-testid="stSidebar"]
    [data-testid="stNumberInput"] button * {

        color: #000000 !important;
        fill: #000000 !important;
    }

    [data-testid="stSidebar"]
    [data-testid="stNumberInput"] input:focus {

        color: #000000 !important;
        -webkit-text-fill-color: #000000 !important;
        background-color: #FFFFFF !important;
        border-color: #2563EB !important;
    }

    /* Main workspace */

    .block-container {
        padding-top: 1.5rem;
        padding-bottom: 2rem;
        max-width: 1450px;
    }

    h1, h2, h3 {
        color: #102A43;
        font-weight: 700;
    }

    .section-heading {
        font-size: 1.15rem;
        font-weight: 700;
        color: #102A43;
        margin-top: 1.1rem;
        margin-bottom: 0.8rem;
    }

    /* Metric cards */

    .metric-card {
        background: #FFFFFF;
        border: 1px solid #D9E2EC;
        border-radius: 12px;
        padding: 18px;
        min-height: 112px;
        box-shadow: 0 2px 8px rgba(16,42,67,0.04);
    }

    .metric-label {
        color: #627D98;
        font-size: 0.82rem;
        font-weight: 600;
        margin-bottom: 8px;
    }

    .metric-value {
        color: #102A43;
        font-size: 1.65rem;
        font-weight: 700;
    }

    .metric-description {
        color: #829AB1;
        font-size: 0.75rem;
        margin-top: 5px;
    }

    /* Buttons */

    .stButton > button {
        background-color: #2563EB;
        color: #FFFFFF;
        border: none;
        border-radius: 8px;
        font-weight: 600;
        min-height: 42px;
    }

    .stButton > button:hover {
        background-color: #1D4ED8;
        color: #FFFFFF;
    }

    .stDownloadButton > button {
        border-radius: 8px;
        border: 1px solid #D9E2EC;
        font-weight: 600;
    }

    [data-testid="stDataFrame"] {
        border: 1px solid #D9E2EC;
        border-radius: 8px;
    }

    /* =====================================================
       COLOR FIX: FORCE READABLE LIGHT THEME ON ALL DEVICES
       (prevents white text on white background when the phone
       is in dark mode)
       ===================================================== */

    :root,
    html,
    body {
        color-scheme: light !important;
    }

    .stApp,
    [data-testid="stAppViewContainer"],
    [data-testid="stMain"],
    [data-testid="stMainBlockContainer"],
    .main {
        background-color: #F4F7FB !important;
        color: #243447 !important;
    }

    [data-testid="stHeader"] {
        background-color: #F4F7FB !important;
    }

    [data-testid="stHeader"] * {
        color: #243447 !important;
    }

    /* Main text */

    [data-testid="stMain"] h1,
    [data-testid="stMain"] h2,
    [data-testid="stMain"] h3,
    [data-testid="stMain"] h4,
    [data-testid="stMain"] h5,
    [data-testid="stMain"] h6 {
        color: #102A43 !important;
    }

    [data-testid="stMain"] p,
    [data-testid="stMain"] li,
    [data-testid="stMain"] label,
    [data-testid="stMain"] strong,
    [data-testid="stMain"] em,
    [data-testid="stMain"] td,
    [data-testid="stMain"] th,
    [data-testid="stMain"] [data-testid="stWidgetLabel"] p,
    [data-testid="stMain"] [data-testid="stMarkdownContainer"] p,
    [data-testid="stMain"] [data-testid="stMarkdownContainer"] li {
        color: #243447 !important;
    }

    [data-testid="stMain"] [data-testid="stCaptionContainer"],
    [data-testid="stMain"] [data-testid="stCaptionContainer"] p {
        color: #627D98 !important;
    }

    .section-heading {
        color: #102A43 !important;
    }

    .metric-card {
        background: #FFFFFF !important;
    }

    .metric-label {
        color: #627D98 !important;
    }

    .metric-value {
        color: #102A43 !important;
    }

    .metric-description {
        color: #829AB1 !important;
    }

    /* Sidebar text (light text on the dark blue sidebar) */

    [data-testid="stSidebar"] p,
    [data-testid="stSidebar"] li,
    [data-testid="stSidebar"] label,
    [data-testid="stSidebar"] span,
    [data-testid="stSidebar"] h1,
    [data-testid="stSidebar"] h2,
    [data-testid="stSidebar"] h3 {
        color: #FFFFFF !important;
    }

    /* Buttons */

    .stButton > button,
    .stButton > button p,
    .stButton > button span {
        background-color: #2563EB !important;
        color: #FFFFFF !important;
    }

    .stButton > button:hover,
    .stButton > button:hover p {
        background-color: #1D4ED8 !important;
        color: #FFFFFF !important;
    }

    .stDownloadButton > button,
    .stDownloadButton > button p,
    .stDownloadButton > button span {
        background-color: #FFFFFF !important;
        color: #102A43 !important;
    }

    .stDownloadButton > button:hover,
    .stDownloadButton > button:hover p {
        background-color: #EFF6FF !important;
        color: #1D4ED8 !important;
    }

    /* Text inputs and text areas */

    [data-testid="stMain"] textarea,
    [data-testid="stMain"] input {
        background-color: #FFFFFF !important;
        color: #102A43 !important;
        -webkit-text-fill-color: #102A43 !important;
        caret-color: #102A43 !important;
    }

    [data-testid="stMain"] textarea::placeholder,
    [data-testid="stMain"] input::placeholder {
        color: #829AB1 !important;
        -webkit-text-fill-color: #829AB1 !important;
    }

    [data-testid="stMain"] [data-baseweb="textarea"],
    [data-testid="stMain"] [data-baseweb="input"],
    [data-testid="stMain"] [data-baseweb="base-input"] {
        background-color: #FFFFFF !important;
        border-color: #D9E2EC !important;
    }

    /* Select boxes and dropdown menus */

    [data-testid="stMain"] [data-baseweb="select"] > div {
        background-color: #FFFFFF !important;
        border-color: #D9E2EC !important;
    }

    [data-testid="stMain"] [data-baseweb="select"] *,
    [data-testid="stMain"] [data-baseweb="select"] input {
        color: #102A43 !important;
        -webkit-text-fill-color: #102A43 !important;
    }

    [data-testid="stMain"] [data-baseweb="select"] svg {
        fill: #102A43 !important;
    }

    [data-baseweb="popover"],
    [data-baseweb="popover"] > div,
    [data-baseweb="menu"],
    ul[role="listbox"] {
        background-color: #FFFFFF !important;
    }

    [data-baseweb="popover"] li,
    [data-baseweb="popover"] li *,
    [data-baseweb="menu"] li,
    [data-baseweb="menu"] li *,
    ul[role="listbox"] li,
    ul[role="listbox"] li * {
        background-color: #FFFFFF !important;
        color: #102A43 !important;
    }

    [data-baseweb="popover"] li:hover,
    [data-baseweb="popover"] li:hover *,
    [data-baseweb="menu"] li:hover,
    [data-baseweb="menu"] li:hover *,
    ul[role="listbox"] li:hover,
    ul[role="listbox"] li:hover *,
    ul[role="listbox"] li[aria-selected="true"],
    ul[role="listbox"] li[aria-selected="true"] * {
        background-color: #EFF6FF !important;
        color: #1D4ED8 !important;
    }

    /* File uploader */

    [data-testid="stFileUploaderDropzone"] {
        background-color: #FFFFFF !important;
        border: 1px dashed #9FB3C8 !important;
    }

    [data-testid="stFileUploaderDropzone"] *,
    [data-testid="stFileUploader"] small,
    [data-testid="stFileUploader"] span,
    [data-testid="stFileUploader"] p {
        color: #243447 !important;
    }

    [data-testid="stFileUploaderDropzone"] button {
        background-color: #F1F5F9 !important;
        color: #102A43 !important;
        border: 1px solid #D9E2EC !important;
    }

    [data-testid="stFileUploaderDropzone"] button * {
        color: #102A43 !important;
    }

    [data-testid="stFileUploaderDropzone"] svg {
        fill: #486581 !important;
    }

    [data-testid="stFileUploader"] [data-testid="stFileUploaderFile"] {
        background-color: #FFFFFF !important;
    }

    /* Radio buttons and checkboxes */

    [data-testid="stRadio"] label,
    [data-testid="stRadio"] label p,
    [data-testid="stRadio"] label div,
    [data-testid="stCheckbox"] label,
    [data-testid="stCheckbox"] label p {
        color: #243447 !important;
    }

    /* Tabs */

    [data-baseweb="tab-list"] {
        background-color: transparent !important;
    }

    [data-baseweb="tab"],
    [data-baseweb="tab"] p,
    [data-baseweb="tab"] span {
        color: #486581 !important;
        background-color: transparent !important;
    }

    [data-baseweb="tab"][aria-selected="true"],
    [data-baseweb="tab"][aria-selected="true"] p,
    [data-baseweb="tab"][aria-selected="true"] span {
        color: #2563EB !important;
    }

    /* Expanders */

    [data-testid="stExpander"] {
        background-color: #FFFFFF !important;
        border: 1px solid #D9E2EC !important;
        border-radius: 8px !important;
    }

    [data-testid="stExpander"] details,
    [data-testid="stExpander"] summary {
        background-color: #FFFFFF !important;
        color: #243447 !important;
    }

    [data-testid="stExpander"] summary p,
    [data-testid="stExpander"] summary span,
    [data-testid="stExpander"] p,
    [data-testid="stExpander"] li,
    [data-testid="stExpander"] label {
        color: #243447 !important;
    }

    [data-testid="stExpander"] summary svg {
        fill: #243447 !important;
        color: #243447 !important;
    }

    /* Alerts: info / success / warning / error */

    [data-testid="stAlert"] {
        background-color: #EAF2FF !important;
        border: 1px solid #BFDBFE !important;
    }

    [data-testid="stAlert"]:has([data-testid="stAlertContentSuccess"]) {
        background-color: #E8F8EF !important;
        border: 1px solid #A7E3C0 !important;
    }

    [data-testid="stAlert"]:has([data-testid="stAlertContentWarning"]) {
        background-color: #FFF6E0 !important;
        border: 1px solid #F6D58E !important;
    }

    [data-testid="stAlert"]:has([data-testid="stAlertContentError"]) {
        background-color: #FDECEC !important;
        border: 1px solid #F5B5B5 !important;
    }

    [data-testid="stAlert"] *,
    [data-testid="stAlert"] p,
    [data-testid="stAlert"] li {
        color: #243447 !important;
    }

    /* Tables / dataframe container */

    [data-testid="stDataFrame"],
    [data-testid="stTable"] {
        background-color: #FFFFFF !important;
    }

    [data-testid="stTable"] td,
    [data-testid="stTable"] th {
        color: #243447 !important;
        background-color: #FFFFFF !important;
    }

    /* Code blocks */

    [data-testid="stMain"] code {
        color: #102A43 !important;
        background-color: #E8EEF5 !important;
    }

    /* Responsive layout */

    @media(max-width: 768px) {

        .block-container {
            padding-left: 1rem;
            padding-right: 1rem;
        }

        .metric-value {
            font-size: 1.3rem;
        }
    }

    </style>
    """,
    unsafe_allow_html=True,
)


# ============================================================
# 4. SCIENTIFIC FUNCTIONS
# ============================================================

def clean_sequence(sequence):
    """Remove whitespace and convert sequence to uppercase."""

    return re.sub(r"\s+", "", str(sequence)).upper()


def validate_sequence(sequence):
    """Validate nucleotide characters using IUPAC symbols."""

    sequence = clean_sequence(sequence)

    invalid_symbols = sorted(
        set(sequence) - VALID_SYMBOLS
    )

    return len(invalid_symbols) == 0, invalid_symbols


def calculate_composition(sequence):

    sequence = clean_sequence(sequence)

    valid, invalid_symbols = validate_sequence(sequence)

    if not valid:
        raise ValueError(
            "Unsupported symbols: "
            + ", ".join(invalid_symbols)
        )

    if not sequence:
        raise ValueError("The sequence is empty.")

    counts = Counter(sequence)

    nucleotide_counts = {
        n: counts.get(n, 0)
        for n in NUCLEOTIDES
    }

    A = nucleotide_counts["A"]
    T = nucleotide_counts["T"]
    G = nucleotide_counts["G"]
    C = nucleotide_counts["C"]
    U = nucleotide_counts["U"]

    canonical = A + T + G + C + U

    ambiguous = sum(
        counts.get(symbol, 0)
        for symbol in AMBIGUOUS_SYMBOLS
    )

    gaps = (
        counts.get("-", 0)
        + counts.get(".", 0)
    )

    if canonical == 0:
        raise ValueError(
            "No canonical nucleotides were found."
        )

    percentages = {
        n: nucleotide_counts[n] / canonical * 100
        for n in NUCLEOTIDES
    }

    frequencies = {
        n: nucleotide_counts[n] / canonical
        for n in NUCLEOTIDES
    }

    gc_count = G + C
    at_count = A + T + U

    gc_content = gc_count / canonical * 100
    at_content = at_count / canonical * 100

    gc_ratio = (
        gc_count / at_count
        if at_count > 0 else None
    )

    at_gc_ratio = (
        at_count / gc_count
        if gc_count > 0 else None
    )

    gc_skew = (
        (G - C) / gc_count
        if gc_count > 0 else None
    )

    at_skew = (
        (A - T - U) / at_count
        if at_count > 0 else None
    )

    return {
        "Sequence Length": len(sequence),
        "Canonical Nucleotides": canonical,
        "Ambiguous Nucleotides": ambiguous,
        "Gaps": gaps,

        "A Count": A,
        "T Count": T,
        "G Count": G,
        "C Count": C,
        "U Count": U,

        "A Percentage (%)": percentages["A"],
        "T Percentage (%)": percentages["T"],
        "G Percentage (%)": percentages["G"],
        "C Percentage (%)": percentages["C"],
        "U Percentage (%)": percentages["U"],

        "A Frequency": frequencies["A"],
        "T Frequency": frequencies["T"],
        "G Frequency": frequencies["G"],
        "C Frequency": frequencies["C"],
        "U Frequency": frequencies["U"],

        "GC Count": gc_count,
        "AT Count": at_count,

        "GC Content (%)": gc_content,
        "AT Content (%)": at_content,

        "GC Ratio": gc_ratio,
        "AT/GC Ratio": at_gc_ratio,

        "GC Skew": gc_skew,
        "AT Skew": at_skew,
    }


def calculate_gc_windows(
    sequence,
    window_size=100,
    step_size=50,
):

    sequence = clean_sequence(sequence)

    valid, invalid = validate_sequence(sequence)

    if not valid:
        raise ValueError(
            f"Invalid symbols: {', '.join(invalid)}"
        )

    if window_size <= 0 or step_size <= 0:
        raise ValueError(
            "Window size and step size must be positive."
        )

    if len(sequence) < window_size:
        return pd.DataFrame()

    results = []

    for start in range(
        0,
        len(sequence) - window_size + 1,
        step_size,
    ):

        end = start + window_size
        window = sequence[start:end]

        counts = Counter(window)

        g_count = counts.get("G", 0)
        c_count = counts.get("C", 0)

        canonical = sum(
            counts.get(n, 0)
            for n in NUCLEOTIDES
        )

        gc_count = g_count + c_count

        gc_percentage = (
            gc_count / canonical * 100
            if canonical > 0 else None
        )

        results.append({
            "Window": len(results) + 1,
            "Start": start + 1,
            "End": end,
            "Window Length": window_size,
            "Canonical Nucleotides": canonical,
            "G Count": g_count,
            "C Count": c_count,
            "GC Count": gc_count,
            "GC Content (%)": gc_percentage,
        })

    return pd.DataFrame(results)


# ============================================================
# 5. INPUT PROCESSING
# ============================================================

def detect_file_format(filename):

    extension = filename.lower().rsplit(".", 1)[-1]

    formats = {
        "fasta": "fasta",
        "fa": "fasta",
        "fna": "fasta",
        "fsa": "fasta",
        "fas": "fasta",
        "gb": "genbank",
        "gbk": "genbank",
        "genbank": "genbank",
        "embl": "embl",
    }

    return formats.get(extension)


def parse_sequence_file(uploaded_file):

    filename = uploaded_file.name
    file_format = detect_file_format(filename)

    try:
        content = uploaded_file.getvalue().decode(
            "utf-8-sig"
        )
    except UnicodeDecodeError:
        raise ValueError(
            f"{filename}: File must contain readable text."
        )

    if not content.strip():
        raise ValueError(f"{filename}: File is empty.")

    records = []

    if file_format:

        try:
            parsed = list(
                SeqIO.parse(
                    io.StringIO(content),
                    file_format,
                )
            )
        except Exception as error:
            raise ValueError(
                f"{filename}: Could not parse file. {error}"
            )

        if not parsed:
            raise ValueError(
                f"{filename}: No sequence records found."
            )

        for record in parsed:

            records.append({
                "ID": str(record.id),
                "Description": str(record.description),
                "Sequence": clean_sequence(str(record.seq)),
                "Source": filename,
            })

    elif filename.lower().endswith((".txt", ".seq")):

        if content.lstrip().startswith(">"):

            parsed = list(
                SeqIO.parse(
                    io.StringIO(content),
                    "fasta",
                )
            )

            for record in parsed:

                records.append({
                    "ID": str(record.id),
                    "Description": str(record.description),
                    "Sequence": clean_sequence(str(record.seq)),
                    "Source": filename,
                })

        else:

            records.append({
                "ID": filename.rsplit(".", 1)[0],
                "Description": "Plain nucleotide sequence",
                "Sequence": clean_sequence(content),
                "Source": filename,
            })

    else:

        raise ValueError(
            f"Unsupported format: {filename}. "
            "Supported formats: FASTA, GenBank, EMBL, TXT and SEQ."
        )

    return records


def parse_pasted_sequences(text_input):

    if not text_input.strip():
        return []

    if text_input.lstrip().startswith(">"):

        try:
            parsed = list(
                SeqIO.parse(
                    io.StringIO(text_input),
                    "fasta",
                )
            )
        except Exception as error:
            raise ValueError(
                f"Could not parse FASTA: {error}"
            )

        return [
            {
                "ID": str(record.id),
                "Description": str(record.description),
                "Sequence": clean_sequence(str(record.seq)),
                "Source": "Pasted input",
            }
            for record in parsed
        ]

    return [{
        "ID": "Pasted_Sequence",
        "Description": "Manually entered sequence",
        "Sequence": clean_sequence(text_input),
        "Source": "Pasted input",
    }]


# ============================================================
# 6. ANALYSIS PIPELINE
# ============================================================

def analyze_records(records, window_size, step_size):

    summary_results = []
    nucleotide_results = []
    window_results = []

    valid_records = []
    errors = []

    for record in records:

        try:

            composition = calculate_composition(
                record["Sequence"]
            )

            summary_results.append({
                "Sequence ID": record["ID"],
                "Description": record["Description"],
                "Source": record["Source"],
                **composition,
            })

            for nucleotide in NUCLEOTIDES:

                nucleotide_results.append({
                    "Sequence ID": record["ID"],
                    "Nucleotide": nucleotide,
                    "Count": composition[
                        f"{nucleotide} Count"
                    ],
                    "Frequency": composition[
                        f"{nucleotide} Frequency"
                    ],
                    "Percentage (%)": composition[
                        f"{nucleotide} Percentage (%)"
                    ],
                })

            windows = calculate_gc_windows(
                record["Sequence"],
                window_size,
                step_size,
            )

            if not windows.empty:

                windows.insert(
                    0,
                    "Sequence ID",
                    record["ID"],
                )

                window_results.append(windows)

            valid_records.append(record)

        except ValueError as error:

            errors.append({
                "Sequence ID": record["ID"],
                "Error": str(error),
            })

    summary_df = pd.DataFrame(summary_results)

    nucleotide_df = pd.DataFrame(nucleotide_results)

    window_df = (
        pd.concat(window_results, ignore_index=True)
        if window_results
        else pd.DataFrame()
    )

    return (
        summary_df,
        nucleotide_df,
        window_df,
        valid_records,
        errors,
    )


# ============================================================
# 7. VISUALIZATION FUNCTIONS
# ============================================================

def create_metric_card(label, value, description=""):

    st.markdown(
        f"""
        <div class="metric-card">
            <div class="metric-label">{label}</div>
            <div class="metric-value">{value}</div>
            <div class="metric-description">{description}</div>
        </div>
        """,
        unsafe_allow_html=True,
    )


def create_composition_chart(composition):

    data = pd.DataFrame({
        "Nucleotide": NUCLEOTIDES,
        "Percentage": [
            composition[f"{n} Percentage (%)"]
            for n in NUCLEOTIDES
        ],
        "Count": [
            composition[f"{n} Count"]
            for n in NUCLEOTIDES
        ],
    })

    fig = px.bar(
        data,
        x="Nucleotide",
        y="Percentage",
        color="Nucleotide",
        color_discrete_map=COLORS,
        text=data["Percentage"].map(
            lambda x: f"{x:.2f}%"
        ),
        hover_data=["Count"],
        title="Nucleotide Composition",
    )

    fig.update_layout(
        plot_bgcolor="white",
        paper_bgcolor="white",
        xaxis_title="Nucleotide",
        yaxis_title="Percentage (%)",
        showlegend=False,
        font=dict(color="#243447"),
        margin=dict(l=20, r=20, t=55, b=20),
    )

    fig.update_traces(
        textposition="outside",
        cliponaxis=False,
    )

    return fig


def create_gc_at_chart(composition):

    data = pd.DataFrame({
        "Category": ["GC Content", "AT Content"],
        "Percentage": [
            composition["GC Content (%)"],
            composition["AT Content (%)"],
        ],
    })

    fig = px.pie(
        data,
        names="Category",
        values="Percentage",
        hole=0.58,
        color="Category",
        color_discrete_map={
            "GC Content": "#2563EB",
            "AT Content": "#14B8A6",
        },
        title="GC / AT Composition",
    )

    fig.update_layout(
        paper_bgcolor="white",
        font=dict(color="#243447"),
        margin=dict(l=20, r=20, t=55, b=20),
    )

    return fig


def create_comparison_chart(summary_df):

    fig = px.bar(
        summary_df,
        x="Sequence ID",
        y="GC Content (%)",
        color="GC Content (%)",
        color_continuous_scale=[
            "#BFDBFE",
            "#2563EB",
            "#102A43",
        ],
        hover_data=[
            "Sequence Length",
            "Canonical Nucleotides",
            "AT Content (%)",
        ],
        title="GC Content Comparison Between Sequences",
    )

    fig.update_layout(
        plot_bgcolor="white",
        paper_bgcolor="white",
        xaxis_title="Sequence",
        yaxis_title="GC Content (%)",
        coloraxis_showscale=False,
        font=dict(color="#243447"),
        margin=dict(l=20, r=20, t=55, b=20),
    )

    return fig


def create_window_chart(window_df, selected_id):

    data = window_df[
        window_df["Sequence ID"] == selected_id
    ].dropna(
        subset=["GC Content (%)"]
    )

    if data.empty:
        return None

    fig = go.Figure()

    fig.add_trace(
        go.Scatter(
            x=data["Start"],
            y=data["GC Content (%)"],
            mode="lines+markers",
            name="GC Content",
            line=dict(
                color="#2563EB",
                width=2.5,
            ),
            marker=dict(size=6),
            hovertemplate=(
                "Position: %{x}<br>"
                "GC Content: %{y:.2f}%"
                "<extra></extra>"
            ),
        )
    )

    fig.update_layout(
        title="Sliding-Window GC Content Profile",
        xaxis_title="Sequence Position (bp)",
        yaxis_title="GC Content (%)",
        plot_bgcolor="white",
        paper_bgcolor="white",
        font=dict(color="#243447"),
        hovermode="x unified",
        margin=dict(l=20, r=20, t=55, b=20),
    )

    fig.update_yaxes(
        range=[0, 100],
        ticksuffix="%",
    )

    return fig


# ============================================================
# 8. EXPORT FUNCTIONS
# ============================================================

def create_excel_export(
    summary_df,
    nucleotide_df,
    window_df,
    errors_df,
):

    output = io.BytesIO()

    with pd.ExcelWriter(
        output,
        engine="openpyxl",
    ) as writer:

        summary_df.to_excel(
            writer,
            sheet_name="Composition Summary",
            index=False,
        )

        nucleotide_df.to_excel(
            writer,
            sheet_name="Nucleotide Details",
            index=False,
        )

        if not window_df.empty:

            window_df.to_excel(
                writer,
                sheet_name="GC Window Profile",
                index=False,
            )

        if not errors_df.empty:

            errors_df.to_excel(
                writer,
                sheet_name="Validation Errors",
                index=False,
            )

    return output.getvalue()


def create_json_export(
    summary_df,
    nucleotide_df,
    window_df,
    errors_df,
):

    results = {
        "application": APP_NAME,
        "version": APP_VERSION,

        "methodology": {
            "gc_content": "(G + C) / canonical nucleotides * 100",
            "at_content": "(A + T + U) / canonical nucleotides * 100",
            "gc_skew": "(G - C) / (G + C)",
            "at_skew": "(A - T - U) / (A + T + U)",
            "ambiguous_nucleotides": "Excluded from canonical percentages",
            "gaps": "Excluded from canonical percentages",
        },

        "summary": json.loads(
            summary_df.to_json(orient="records")
        ),

        "nucleotide_details": json.loads(
            nucleotide_df.to_json(orient="records")
        ),

        "gc_window_profile": (
            json.loads(window_df.to_json(orient="records"))
            if not window_df.empty else []
        ),

        "validation_errors": (
            json.loads(errors_df.to_json(orient="records"))
            if not errors_df.empty else []
        ),
    }

    return json.dumps(
        results,
        indent=4,
        allow_nan=False,
    ).encode("utf-8")


# ============================================================
# 9. SIDEBAR
# ============================================================

st.sidebar.markdown(
    """
    <h2 style="color:white; margin-bottom:3px;">
        Genoweb Tools
    </h2>

    <p style="color:#BCCCDC; font-size:12px;">
        Bioinformatics Analysis Platform
    </p>
    """,
    unsafe_allow_html=True,
)

st.sidebar.divider()

st.sidebar.markdown("### Tool Information")

st.sidebar.markdown(
    f"""
    **Tool:** {APP_NAME}

    **Tool ID:** 04

    **Version:** {APP_VERSION}

    **Category:** Genome Composition
    """
)

st.sidebar.divider()

st.sidebar.markdown("### Analysis Parameters")

window_size = st.sidebar.number_input(
    "Sliding Window Size (bp)",
    min_value=10,
    max_value=1000000,
    value=100,
    step=10,
    help="Number of nucleotides in each sliding window.",
)

step_size = st.sidebar.number_input(
    "Step Size (bp)",
    min_value=1,
    max_value=1000000,
    value=50,
    step=10,
    help="Distance between consecutive window starting positions.",
)

st.sidebar.caption(
    "Sliding-window analysis requires a sequence "
    "at least as long as the selected window."
)

st.sidebar.divider()

st.sidebar.markdown("### Supported Formats")

st.sidebar.markdown(
    """
    - FASTA (.fasta, .fa, .fna, .fsa)
    - GenBank (.gb, .gbk, .genbank)
    - EMBL (.embl)
    - Plain sequence (.txt, .seq)
    """
)


# ============================================================
# 10. MAIN APPLICATION INTERFACE
# ============================================================

st.title("Nucleotide Composition Analyzer")

st.caption(
    "Quantitative analysis of nucleotide composition, "
    "GC content, nucleotide frequencies and sequence-level "
    "GC variation."
)

st.divider()

st.markdown(
    '<div class="section-heading">01. Sequence Input</div>',
    unsafe_allow_html=True,
)

input_method = st.radio(
    "Select input method",
    [
        "Upload Sequence Files",
        "Paste Sequence",
    ],
    horizontal=True,
)

records = []

if input_method == "Upload Sequence Files":

    uploaded_files = st.file_uploader(
        "Upload nucleotide sequence files",
        type=[
            "fasta",
            "fa",
            "fna",
            "fsa",
            "fas",
            "gb",
            "gbk",
            "genbank",
            "embl",
            "txt",
            "seq",
        ],
        accept_multiple_files=True,
        help=(
            "Multiple files and multiple sequence records "
            "per file are supported."
        ),
    )

    if uploaded_files:

        for uploaded_file in uploaded_files:

            try:

                records.extend(
                    parse_sequence_file(uploaded_file)
                )

            except ValueError as error:

                st.error(str(error))

else:

    sequence_input = st.text_area(
        "Enter nucleotide sequence or FASTA records",
        height=180,
        placeholder=(
            ">Sequence_1\n"
            "ATGCGCGATCGATCGATCGATCG\n\n"
            ">Sequence_2\n"
            "ATATGCGCGCTATATCGATCG"
        ),
    )

    if sequence_input.strip():

        try:

            records = parse_pasted_sequences(
                sequence_input
            )

        except ValueError as error:

            st.error(str(error))


# ============================================================
# 11. INPUT VALIDATION
# ============================================================

if records:

    seen_ids = Counter()

    for record in records:

        original_id = record["ID"]

        seen_ids[original_id] += 1

        if seen_ids[original_id] > 1:

            record["ID"] = (
                f"{original_id}_{seen_ids[original_id]}"
            )

    st.success(
        f"{len(records)} sequence record(s) loaded successfully."
    )

    input_df = pd.DataFrame([
        {
            "Sequence ID": record["ID"],
            "Description": record["Description"],
            "Source": record["Source"],
            "Sequence Length": len(record["Sequence"]),
        }
        for record in records
    ])

    with st.expander(
        "View loaded sequence records",
        expanded=False,
    ):

        st.dataframe(
            input_df,
            use_container_width=True,
            hide_index=True,
        )


# ============================================================
# 12. RUN ANALYSIS
# ============================================================

st.divider()

st.markdown(
    '<div class="section-heading">02. Analysis</div>',
    unsafe_allow_html=True,
)

if records:

    if st.button(
        "Run Nucleotide Composition Analysis",
        type="primary",
        use_container_width=True,
    ):

        with st.spinner(
            "Calculating nucleotide composition and GC profiles..."
        ):

            (
                summary_df,
                nucleotide_df,
                window_df,
                valid_records,
                errors,
            ) = analyze_records(
                records,
                int(window_size),
                int(step_size),
            )

            st.session_state["nca_results"] = {
                "summary": summary_df,
                "nucleotide": nucleotide_df,
                "windows": window_df,
                "valid_records": valid_records,
                "errors": errors,
                "window_size": int(window_size),
                "step_size": int(step_size),
            }

        st.success("Analysis completed.")

else:

    st.info(
        "Upload a sequence file or paste a nucleotide sequence "
        "to begin the analysis."
    )


# ============================================================
# 13. RESULTS PRESENTATION
# ============================================================

if "nca_results" in st.session_state:

    results = st.session_state["nca_results"]

    summary_df = results["summary"]
    nucleotide_df = results["nucleotide"]
    window_df = results["windows"]
    valid_records = results["valid_records"]
    errors = results["errors"]

    st.divider()

    st.markdown(
        '<div class="section-heading">03. Results Overview</div>',
        unsafe_allow_html=True,
    )

    if summary_df.empty:

        st.error(
            "No valid sequences were available for analysis."
        )

    else:

        total_sequences = len(summary_df)

        mean_gc = summary_df[
            "GC Content (%)"
        ].mean()

        mean_at = summary_df[
            "AT Content (%)"
        ].mean()

        total_bases = summary_df[
            "Canonical Nucleotides"
        ].sum()

        col1, col2, col3, col4 = st.columns(4)

        with col1:

            create_metric_card(
                "Analyzed Sequences",
                f"{total_sequences:,}",
                "Valid sequence records",
            )

        with col2:

            create_metric_card(
                "Mean GC Content",
                f"{mean_gc:.2f}%",
                "Mean across sequences",
            )

        with col3:

            create_metric_card(
                "Mean AT Content",
                f"{mean_at:.2f}%",
                "Mean across sequences",
            )

        with col4:

            create_metric_card(
                "Total Canonical Bases",
                f"{total_bases:,}",
                "A + T + G + C + U",
            )

        tab1, tab2, tab3, tab4, tab5 = st.tabs([
            "Composition",
            "GC Analysis",
            "Sliding Window",
            "Sequence Comparison",
            "Data & Export",
        ])

        # ====================================================
        # TAB 1: COMPOSITION
        # ====================================================

        with tab1:

            st.markdown("### Nucleotide Composition")

            selected_sequence = st.selectbox(
                "Select sequence",
                summary_df["Sequence ID"].tolist(),
                key="composition_sequence",
            )

            selected_row = summary_df[
                summary_df["Sequence ID"]
                == selected_sequence
            ].iloc[0]

            selected_record = next(
                record
                for record in valid_records
                if record["ID"] == selected_sequence
            )

            selected_composition = calculate_composition(
                selected_record["Sequence"]
            )

            c1, c2 = st.columns(2)

            with c1:

                st.plotly_chart(
                    create_composition_chart(
                        selected_composition
                    ),
                    use_container_width=True,
                )

            with c2:

                st.plotly_chart(
                    create_gc_at_chart(
                        selected_composition
                    ),
                    use_container_width=True,
                )

            st.markdown(
                "### Nucleotide Counts and Percentages"
            )

            detail_table = nucleotide_df[
                nucleotide_df["Sequence ID"]
                == selected_sequence
            ].copy()

            detail_table["Frequency"] = (
                detail_table["Frequency"].round(6)
            )

            detail_table["Percentage (%)"] = (
                detail_table["Percentage (%)"].round(4)
            )

            st.dataframe(
                detail_table[
                    [
                        "Nucleotide",
                        "Count",
                        "Frequency",
                        "Percentage (%)",
                    ]
                ],
                use_container_width=True,
                hide_index=True,
            )

            st.caption(
                "Percentages and frequencies use the total "
                "number of canonical nucleotides."
            )

            with st.expander(
                "Additional composition statistics"
            ):

                st.dataframe(
                    pd.DataFrame({
                        "Parameter": [
                            "Total sequence length",
                            "Canonical nucleotides",
                            "Ambiguous nucleotides",
                            "Gaps",
                            "GC count",
                            "AT count",
                        ],
                        "Value": [
                            selected_row["Sequence Length"],
                            selected_row["Canonical Nucleotides"],
                            selected_row["Ambiguous Nucleotides"],
                            selected_row["Gaps"],
                            selected_row["GC Count"],
                            selected_row["AT Count"],
                        ],
                    }),
                    use_container_width=True,
                    hide_index=True,
                )

        # ====================================================
        # TAB 2: GC ANALYSIS
        # ====================================================

        with tab2:

            st.markdown("### GC Content Analysis")

            selected_gc = st.selectbox(
                "Select sequence for GC analysis",
                summary_df["Sequence ID"].tolist(),
                key="gc_sequence",
            )

            gc_row = summary_df[
                summary_df["Sequence ID"] == selected_gc
            ].iloc[0]

            gc1, gc2, gc3 = st.columns(3)

            with gc1:

                create_metric_card(
                    "GC Content",
                    f'{gc_row["GC Content (%)"]:.2f}%',
                    "Percentage of G and C",
                )

            with gc2:

                create_metric_card(
                    "AT Content",
                    f'{gc_row["AT Content (%)"]:.2f}%',
                    "Percentage of A, T and U",
                )

            with gc3:

                ratio = gc_row["GC Ratio"]

                create_metric_card(
                    "GC / AT Ratio",
                    f"{ratio:.4f}" if pd.notna(ratio) else "N/A",
                    "GC count divided by AT count",
                )

            st.markdown("### GC and AT Skew")

            skew1, skew2 = st.columns(2)

            with skew1:

                gc_skew = gc_row["GC Skew"]

                create_metric_card(
                    "GC Skew",
                    f"{gc_skew:.4f}" if pd.notna(gc_skew) else "N/A",
                    "(G - C) / (G + C)",
                )

            with skew2:

                at_skew = gc_row["AT Skew"]

                create_metric_card(
                    "AT Skew",
                    f"{at_skew:.4f}" if pd.notna(at_skew) else "N/A",
                    "(A - T - U) / (A + T + U)",
                )

            with st.expander("Scientific interpretation"):

                st.markdown(
                    """
                    **GC content**

                    GC content represents the proportion of
                    guanine and cytosine among canonical
                    nucleotides.

                    **AT content**

                    AT content represents the proportion of
                    adenine, thymine and uracil.

                    **GC skew**

                    Positive GC skew indicates a relative
                    excess of G over C. Negative GC skew
                    indicates a relative excess of C over G.

                    **AT skew**

                    Positive AT skew indicates a relative
                    excess of A over T/U. Negative AT skew
                    indicates a relative excess of T/U over A.

                    Skew values range from -1 to +1 when
                    their respective denominators are nonzero.
                    """
                )

        # ====================================================
        # TAB 3: SLIDING WINDOW
        # ====================================================

        with tab3:

            st.markdown(
                "### Sliding-Window GC Content Profile"
            )

            st.caption(
                f"Window size: {results['window_size']} bp | "
                f"Step size: {results['step_size']} bp"
            )

            if not window_df.empty:

                selected_window_sequence = st.selectbox(
                    "Select sequence",
                    window_df["Sequence ID"].unique().tolist(),
                    key="window_sequence",
                )

                window_chart = create_window_chart(
                    window_df,
                    selected_window_sequence,
                )

                if window_chart is not None:

                    st.plotly_chart(
                        window_chart,
                        use_container_width=True,
                    )

                    selected_windows = window_df[
                        window_df["Sequence ID"]
                        == selected_window_sequence
                    ]

                    st.markdown("### Window-Level Results")

                    st.dataframe(
                        selected_windows,
                        use_container_width=True,
                        hide_index=True,
                    )

                    available_gc = selected_windows[
                        "GC Content (%)"
                    ].dropna()

                    if not available_gc.empty:

                        w1, w2, w3 = st.columns(3)

                        with w1:

                            create_metric_card(
                                "Mean Window GC",
                                f"{available_gc.mean():.2f}%",
                                "Mean of valid windows",
                            )

                        with w2:

                            create_metric_card(
                                "Minimum Window GC",
                                f"{available_gc.min():.2f}%",
                                "Lowest window GC content",
                            )

                        with w3:

                            create_metric_card(
                                "Maximum Window GC",
                                f"{available_gc.max():.2f}%",
                                "Highest window GC content",
                            )

                else:

                    st.info(
                        "No windows with canonical nucleotides "
                        "are available for this sequence."
                    )

            else:

                st.info(
                    "Sliding-window analysis is unavailable. "
                    "The sequences may be shorter than the selected "
                    "window size. Reduce the window size in the "
                    "sidebar to enable this analysis."
                )

        # ====================================================
        # TAB 4: SEQUENCE COMPARISON
        # ====================================================

        with tab4:

            st.markdown(
                "### Comparative Nucleotide Composition"
            )

            if len(summary_df) > 1:

                st.plotly_chart(
                    create_comparison_chart(summary_df),
                    use_container_width=True,
                )

                st.markdown(
                    "### GC Content and Nucleotide Comparison"
                )

                comparison_columns = [
                    "Sequence ID",
                    "Sequence Length",
                    "Canonical Nucleotides",
                    "GC Content (%)",
                    "AT Content (%)",
                    "GC Ratio",
                    "GC Skew",
                    "AT Skew",
                ]

                st.dataframe(
                    summary_df[comparison_columns],
                    use_container_width=True,
                    hide_index=True,
                )

                st.markdown(
                    "### Individual Nucleotide Percentages"
                )

                percentage_columns = [
                    "Sequence ID",
                    "A Percentage (%)",
                    "T Percentage (%)",
                    "G Percentage (%)",
                    "C Percentage (%)",
                    "U Percentage (%)",
                ]

                st.dataframe(
                    summary_df[percentage_columns],
                    use_container_width=True,
                    hide_index=True,
                )

            else:

                st.info(
                    "Upload at least two sequences to enable "
                    "comparative analysis."
                )

        # ====================================================
        # TAB 5: DATA AND EXPORT
        # ====================================================

        with tab5:

            st.markdown(
                "### Complete Composition Results"
            )

            st.dataframe(
                summary_df,
                use_container_width=True,
                hide_index=True,
            )

            st.markdown("### Export Analysis Results")

            st.caption(
                "Exports contain actual calculated results "
                "from all successfully analyzed sequences."
            )

            errors_df = pd.DataFrame(errors)

            excel_data = create_excel_export(
                summary_df,
                nucleotide_df,
                window_df,
                errors_df,
            )

            json_data = create_json_export(
                summary_df,
                nucleotide_df,
                window_df,
                errors_df,
            )

            csv_data = summary_df.to_csv(
                index=False
            ).encode("utf-8-sig")

            exp1, exp2, exp3 = st.columns(3)

            with exp1:

                st.download_button(
                    "Download CSV",
                    data=csv_data,
                    file_name="nucleotide_composition.csv",
                    mime="text/csv",
                    use_container_width=True,
                )

            with exp2:

                st.download_button(
                    "Download Excel",
                    data=excel_data,
                    file_name="nucleotide_composition.xlsx",
                    mime=(
                        "application/vnd.openxmlformats-officedocument."
                        "spreadsheetml.sheet"
                    ),
                    use_container_width=True,
                )

            with exp3:

                st.download_button(
                    "Download JSON",
                    data=json_data,
                    file_name="nucleotide_composition.json",
                    mime="application/json",
                    use_container_width=True,
                )

            if not window_df.empty:

                st.download_button(
                    "Download GC Window Profile CSV",
                    data=window_df.to_csv(
                        index=False
                    ).encode("utf-8-sig"),
                    file_name="gc_window_profile.csv",
                    mime="text/csv",
                )

            if not errors_df.empty:

                st.warning(
                    f"{len(errors_df)} record(s) could not be analyzed."
                )

                with st.expander("View validation errors"):

                    st.dataframe(
                        errors_df,
                        use_container_width=True,
                        hide_index=True,
                    )

        # ====================================================
        # APPLICATION FOOTER
        # ====================================================

        st.caption(
            f"Genoweb Tools | {APP_NAME} | "
            f"Version {APP_VERSION}"
        )

else:

    st.divider()

    st.markdown("### Scientific Scope")

    st.markdown(
        """
        This tool focuses on nucleotide composition and
        GC-related sequence characterization.

        It provides quantitative measurements of nucleotide
        abundance, relative frequencies, GC/AT composition,
        nucleotide skews and local GC variation.

        Upload your nucleotide sequences to begin.
        """
    )
