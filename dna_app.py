import pandas as pd
import streamlit as st
import altair as alt
import os
from PIL import Image

# --------------------------------------------------
# Page Config
# --------------------------------------------------
st.set_page_config(page_title="Advanced DNA Bioinformatics App", layout="wide")

# --------------------------------------------------
# Load Image
# --------------------------------------------------
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
image_path = os.path.join(BASE_DIR, "dna_image.png")

if os.path.exists(image_path):
    st.image(Image.open(image_path), use_container_width=True)

st.title("🧬 Advanced DNA Bioinformatics Toolkit")

st.markdown("""
<style>
.banner {
    width: 100%;
    overflow: hidden;
    white-space: nowrap;
    box-sizing: border-box;
}

.banner-content {
    display: inline-block;
    padding-left: 100%;
    animation: scroll 20s linear infinite;
    font-size: 18px;
    font-weight: 600;
}

@keyframes scroll {
    0% { transform: translate(0, 0); }
    100% { transform: translate(-100%, 0); }
}

.feature-box {
    background-color: #f4f8fb;
    padding: 15px;
    border-radius: 10px;
    text-align: center;
    box-shadow: 0px 2px 6px rgba(0,0,0,0.1);
}
</style>

<div class="banner">
  <div class="banner-content">
    🧬 Nucleotide Composition  •  
    📊 GC Content Analysis  •  
    🧪 Codon Frequency Mapping  •  
    🔬 Amino Acid Translation  •  
    📈 Sliding Window GC Plot  •  
    🧫 ORF Detection & Mapping  •  
  </div>
</div>
""", unsafe_allow_html=True)

# --------------------------------------------------
# Input Section
# --------------------------------------------------
st.header("📥 Input DNA Sequence")

default_sequence = """>Sample DNA
ATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC
TACGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGA"""

sequence_raw = st.text_area("Paste DNA sequence:", value=default_sequence, height=200)

# Clean FASTA format
lines = sequence_raw.splitlines()
if lines and lines[0].startswith(">"):
    lines = lines[1:]

sequence = "".join(lines).replace(" ", "").upper()
sequence = "".join([n for n in sequence if n in ["A", "T", "C", "G"]])

seq_len = len(sequence)

# --------------------------------------------------
# Basic Analysis
# --------------------------------------------------
def nucleotide_composition(seq):
    return {n: seq.count(n) for n in "ATCG"}

def gc_content(seq):
    if len(seq) == 0:
        return 0
    return (seq.count("G") + seq.count("C")) / len(seq) * 100

if seq_len > 0:

    st.subheader("📊 Basic Statistics")

    comp = nucleotide_composition(sequence)
    gc = gc_content(sequence)

    col1, col2, col3 = st.columns(3)
    col1.metric("Sequence Length", seq_len)
    col2.metric("GC Content (%)", f"{gc:.2f}%")
    col3.metric("AT Content (%)", f"{100-gc:.2f}%")

    comp_df = pd.DataFrame({
        "Nucleotide": comp.keys(),
        "Count": comp.values()
    })

    comp_df["Percentage"] = comp_df["Count"] / seq_len * 100

    st.altair_chart(
        alt.Chart(comp_df).mark_bar().encode(
            x="Nucleotide",
            y="Count",
            color="Nucleotide"
        ),
        use_container_width=True
    )

    # --------------------------------------------------
    # Codon Frequency Mapping
    # --------------------------------------------------
    st.subheader("🧬 Advanced Codon Usage Infographic")

    # --- Standard Codon Table ---
    codon_table = {
        'TTT':'F','TTC':'F','TTA':'L','TTG':'L',
        'CTT':'L','CTC':'L','CTA':'L','CTG':'L',
        'ATT':'I','ATC':'I','ATA':'I','ATG':'M',
        'GTT':'V','GTC':'V','GTA':'V','GTG':'V',
        'TCT':'S','TCC':'S','TCA':'S','TCG':'S',
        'CCT':'P','CCC':'P','CCA':'P','CCG':'P',
        'ACT':'T','ACC':'T','ACA':'T','ACG':'T',
        'GCT':'A','GCC':'A','GCA':'A','GCG':'A',
        'TAT':'Y','TAC':'Y','TAA':'STOP','TAG':'STOP',
        'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
        'AAT':'N','AAC':'N','AAA':'K','AAG':'K',
        'GAT':'D','GAC':'D','GAA':'E','GAG':'E',
        'TGT':'C','TGC':'C','TGA':'STOP','TGG':'W',
        'CGT':'R','CGC':'R','CGA':'R','CGG':'R',
        'AGT':'S','AGC':'S','AGA':'R','AGG':'R',
        'GGT':'G','GGC':'G','GGA':'G','GGG':'G'
    }

    # --- Generate Codons ---
    codons = [sequence[i:i+3] for i in range(0, len(sequence)-2, 3)]
    valid_codons = [c for c in codons if len(c) == 3]

    codon_counts = pd.Series(valid_codons).value_counts()

    bases = ["T", "C", "A", "G"]
    grid_data = []

    for first in bases:
        for second in bases:
            for third in bases:
                codon = first + second + third
                count = codon_counts.get(codon, 0)
                aa = codon_table.get(codon, "?")
                grid_data.append({
                    "First": first,
                    "Second": second,
                    "Third": third,
                    "Codon": codon,
                    "AminoAcid": aa,
                    "Count": count
                })

    codon_df = pd.DataFrame(grid_data)

    # --- Percentage View ---
    total_codons = codon_df["Count"].sum()
    if total_codons > 0:
        codon_df["Percentage"] = codon_df["Count"] / total_codons * 100
    else:
        codon_df["Percentage"] = 0

    # --- Most Frequent Codon ---
    max_percent = codon_df["Percentage"].max()
    codon_df["MostFrequent"] = codon_df["Percentage"] == max_percent

    # --- Heatmap Visualization ---
    import altair as alt

    heatmap = alt.Chart(codon_df).mark_rect(stroke='black').encode(
        x=alt.X("Third:N", title="3rd Base"),
        y=alt.Y("Second:N", title="2nd Base"),
        facet=alt.Facet("First:N", columns=4, title="1st Base"),
        color=alt.Color(
            "Percentage:Q",
            scale=alt.Scale(scheme="viridis"),
            legend=alt.Legend(title="Usage (%)")
        ),
        tooltip=["Codon", "AminoAcid", "Count", "Percentage"]
    ).properties(width=100, height=100)

    st.altair_chart(heatmap, use_container_width=True)

    # --- Styled Table Highlighting (Fixed) ---
    display_df = codon_df.copy()

    def highlight_rows(row):
        if row["AminoAcid"] == "STOP":
            return ["background-color: #ffcccc"] * len(row)
        elif row["MostFrequent"]:
            return ["background-color: #ccffcc"] * len(row)
        else:
            return [""] * len(row)

    styled_table = (
        display_df
        .sort_values("Percentage", ascending=False)
        .style
        .apply(highlight_rows, axis=1)
        .format({"Percentage": "{:.2f}%"})
    )

    # Only show selected columns visually
    st.dataframe(
        styled_table.hide(axis="columns", subset=["First","Second","Third","MostFrequent"]),
        use_container_width=True
    )
    # --------------------------------------------------
    # Amino Acid Translation
    # --------------------------------------------------
    st.subheader("🔬 Amino Acid Translation")

    codon_table = {
        'TTT':'F','TTC':'F','TTA':'L','TTG':'L',
        'CTT':'L','CTC':'L','CTA':'L','CTG':'L',
        'ATT':'I','ATC':'I','ATA':'I','ATG':'M',
        'GTT':'V','GTC':'V','GTA':'V','GTG':'V',
        'TCT':'S','TCC':'S','TCA':'S','TCG':'S',
        'CCT':'P','CCC':'P','CCA':'P','CCG':'P',
        'ACT':'T','ACC':'T','ACA':'T','ACG':'T',
        'GCT':'A','GCC':'A','GCA':'A','GCG':'A',
        'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*',
        'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
        'AAT':'N','AAC':'N','AAA':'K','AAG':'K',
        'GAT':'D','GAC':'D','GAA':'E','GAG':'E',
        'TGT':'C','TGC':'C','TGA':'*','TGG':'W',
        'CGT':'R','CGC':'R','CGA':'R','CGG':'R',
        'AGT':'S','AGC':'S','AGA':'R','AGG':'R',
        'GGT':'G','GGC':'G','GGA':'G','GGG':'G'
    }

    protein = "".join([codon_table.get(c, "?") for c in codons])
    st.text_area("Translated Protein Sequence:", protein, height=100)

    # --------------------------------------------------
    # Sliding Window GC Content
    # --------------------------------------------------
    st.subheader("📈 Sliding Window GC Content")

    window = st.slider("Window Size", 10, 200, 50)

    gc_values = []
    positions = []

    for i in range(0, len(sequence)-window+1):
        window_seq = sequence[i:i+window]
        gc_values.append(gc_content(window_seq))
        positions.append(i)

    gc_df = pd.DataFrame({
        "Position": positions,
        "GC_Content": gc_values
    })

    st.altair_chart(
        alt.Chart(gc_df).mark_line().encode(
            x="Position",
            y="GC_Content"
        ),
        use_container_width=True
    )

    # --------------------------------------------------
    # ORF Detection
    # --------------------------------------------------
    st.subheader("🧪 Open Reading Frames (ORFs)")

    start_codon = "ATG"
    stop_codons = ["TAA", "TAG", "TGA"]

    orfs = []

    for i in range(len(sequence)):
        if sequence[i:i+3] == start_codon:
            for j in range(i+3, len(sequence), 3):
                if sequence[j:j+3] in stop_codons:
                    orfs.append((i, j+3))
                    break

    if orfs:
        orf_df = pd.DataFrame(orfs, columns=["Start", "End"])
        orf_df["Length"] = orf_df["End"] - orf_df["Start"]
        st.dataframe(orf_df)
    else:
        st.info("No ORFs detected.")

    # --------------------------------------------------
    # Download Results
    # --------------------------------------------------
    st.subheader("⬇ Download Results")

    st.download_button(
        "Download Nucleotide Composition CSV",
        comp_df.to_csv(index=False),
        file_name="nucleotide_composition.csv",
        mime="text/csv"
    )

else:
    st.warning("Please enter a valid DNA sequence.")