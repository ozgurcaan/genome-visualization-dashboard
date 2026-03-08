import streamlit as st
import pandas as pd
import matplotlib.pyplot as plt
import plotly.express as px
import plotly.graph_objects as go
from pathlib import Path

from data.ensembl_api import EnsemblAPI
from data.parse_vcf import VCFReader
from viz.plot_genes import (
    plot_gene_structure,
    plot_variant_track,
    plot_interactive_genes,
    plot_variant_density
)


st.set_page_config(
    page_title="Genome Visualization Dashboard",
    page_icon="🧬",
    layout="wide"
)

st.title("🧬 Genome Visualization Dashboard")
st.markdown("Interactive visualization of genomic data using Ensembl API")


API = EnsemblAPI(species="homo_sapiens")

with st.sidebar:
    st.header("Navigation")
    page = st.radio("Go to", ["Gene Search", "Region Browser", "Variant Analysis"])
    
    st.header("Settings")
    species = st.selectbox(
        "Species",
        ["homo_sapiens", "mus_musculus", "drosophila_melanogaster", "arabidopsis_thaliana"],
        index=0
    )
    
    if species:
        API = EnsemblAPI(species=species)


if page == "Gene Search":
    st.header("🔍 Gene Search")
    
    col1, col2 = st.columns([2, 1])
    
    with col1:
        gene_name = st.text_input("Enter gene name (e.g., BRCA1, TP53)", value="BRCA1")
    
    with col2:
        search_btn = st.button("Search Gene", type="primary")
    
    if search_btn and gene_name:
        with st.spinner("Fetching gene information..."):
            try:
                gene_data = API.search_gene(gene_name)
                
                st.success(f"Found: {gene_data.get('display_name', gene_name)}")
                
                col1, col2, col3 = st.columns(3)
                
                with col1:
                    st.metric("Chromosome", gene_data.get("chromosome", "N/A"))
                with col2:
                    st.metric("Start", f"{gene_data.get('start', 0):,}")
                with col3:
                    st.metric("End", f"{gene_data.get('end', 0):,}")
                
                st.subheader("Gene Details")
                
                details_df = pd.DataFrame([
                    {"Property": "Gene ID", "Value": gene_data.get("id", "N/A")},
                    {"Property": "Display Name", "Value": gene_data.get("display_name", "N/A")},
                    {"Property": "Strand", "Value": "+" if gene_data.get("strand") == 1 else "-"},
                    {"Property": "Description", "Value": gene_data.get("description", "N/A")},
                ])
                st.table(details_df)
                
                with st.expander("View Gene Structure"):
                    transcripts = gene_data.get("Transcript", [])
                    
                    if transcripts:
                        fig = plot_gene_structure(gene_data, transcripts)
                        st.pyplot(fig)
                    else:
                        st.info("No transcript data available")
                
                with st.expander("View Transcripts"):
                    transcripts = gene_data.get("Transcript", [])
                    
                    if transcripts:
                        transcript_data = []
                        for t in transcripts:
                            transcript_data.append({
                                "Transcript ID": t.get("id", "N/A"),
                                "Start": t.get("start", 0),
                                "End": t.get("end", 0),
                                "Strand": "+" if t.get("strand") == 1 else "-",
                                "Biotype": t.get("biotype", "N/A")
                            })
                        
                        st.dataframe(pd.DataFrame(transcript_data))
                    else:
                        st.info("No transcripts found")
                        
            except Exception as e:
                st.error(f"Error fetching gene: {str(e)}")


elif page == "Region Browser":
    st.header("🗺️ Region Browser")
    
    col1, col2, col3, col4 = st.columns(4)
    
    with col1:
        chrom = st.selectbox(
            "Chromosome",
            [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"],
            index=0
        )
    
    with col2:
        start_pos = st.number_input("Start", value=33000000, step=1000)
    
    with col3:
        end_pos = st.number_input("End", value=33500000, step=1000)
    
    with col4:
        fetch_btn = st.button("Fetch Region Data", type="primary")
    
    if fetch_btn:
        with st.spinner("Fetching genomic region data..."):
            try:
                chrom_name = chrom.replace("chr", "")
                
                genes = API.get_overlap_region(
                    chrom_name,
                    start_pos,
                    end_pos,
                    feature_type="gene"
                )
                
                st.success(f"Found {len(genes)} genes in this region")
                
                if genes:
                    genes_df = pd.DataFrame([
                        {
                            "Gene": g.get("external_name", g.get("id", "N/A")),
                            "ID": g.get("id", "N/A"),
                            "Start": g.get("start", 0),
                            "End": g.get("end", 0),
                            "Strand": "+" if g.get("strand") == 1 else "-",
                            "Biotype": g.get("biotype", "N/A")
                        }
                        for g in genes
                    ])
                    
                    st.dataframe(genes_df, use_container_width=True)
                    
                    st.subheader("Interactive Gene Map")
                    fig = plot_interactive_genes(genes_df, chrom_name, start_pos, end_pos)
                    st.plotly_chart(fig, use_container_width=True)
                    
                    st.subheader("Region Statistics")
                    col1, col2, col3 = st.columns(3)
                    
                    with col1:
                        st.metric("Region Size", f"{end_pos - start_pos:,} bp")
                    with col2:
                        st.metric("Gene Count", len(genes))
                    with col3:
                        gene_lengths = [g.get("end", 0) - g.get("start", 0) for g in genes]
                        avg_length = sum(gene_lengths) / len(gene_lengths) if gene_lengths else 0
                        st.metric("Avg Gene Length", f"{avg_length:,.0f} bp")
                        
            except Exception as e:
                st.error(f"Error fetching region data: {str(e)}")


elif page == "Variant Analysis":
    st.header("🧪 Variant Analysis")
    
    col1, col2 = st.columns([1, 1])
    
    with col1:
        analysis_type = st.radio(
            "Analysis Type",
            ["Fetch from Ensembl", "Upload VCF File"]
        )
    
    if analysis_type == "Fetch from Ensembl":
        col1, col2, col3 = st.columns(3)
        
        with col1:
            vcf_chrom = st.selectbox(
                "Chromosome",
                [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"],
                index=0
            )
        
        with col2:
            vcf_start = st.number_input("Start", value=33000000)
        
        with col3:
            vcf_end = st.number_input("End", value=33100000)
        
        if st.button("Fetch Variants"):
            with st.spinner("Fetching variants..."):
                try:
                    chrom_name = vcf_chrom.replace("chr", "")
                    
                    variants = API.get_variants_in_region(
                        chrom_name,
                        vcf_start,
                        vcf_end
                    )
                    
                    st.success(f"Found {len(variants)} variants")
                    
                    if variants:
                        variant_df = pd.DataFrame([
                            {
                                "ID": v.get("id", "N/A"),
                                "Position": v.get("start", 0),
                                "End": v.get("end", 0),
                                "Reference": v.get("alleles", [""])[0] if v.get("alleles") else "",
                                "Alternate": v.get("alleles", [""])[1] if v.get("alleles") and len(v.get("alleles", [])) > 1 else "",
                                "Consequence": v.get("consequence_type", "N/A")
                            }
                            for v in variants
                        ])
                        
                        st.dataframe(variant_df, use_container_width=True)
                        
                        col1, col2 = st.columns(2)
                        
                        with col1:
                            fig_static = plot_variant_track(
                                variants,
                                chrom_name,
                                vcf_start,
                                vcf_end
                            )
                            st.pyplot(fig_static)
                        
                        with col2:
                            fig_interactive = plot_variant_density(
                                variants,
                                chrom_name,
                                vcf_start,
                                vcf_end
                            )
                            st.plotly_chart(fig_interactive, use_container_width=True)
                    else:
                        st.info("No variants found in this region")
                        
                except Exception as e:
                    st.error(f"Error fetching variants: {str(e)}")
    
    else:
        uploaded_file = st.file_uploader("Upload VCF file", type=["vcf", "vcf.gz"])
        
        if uploaded_file:
            with st.spinner("Parsing VCF file..."):
                try:
                    import tempfile
                    import os
                    
                    with tempfile.NamedTemporaryFile(delete=False, suffix=".vcf") as tmp:
                        tmp.write(uploaded_file.getvalue())
                        tmp_path = tmp.name
                    
                    vcf_reader = VCFReader(tmp_path)
                    
                    col1, col2, col3 = st.columns(3)
                    
                    with col1:
                        filter_chrom = st.text_input("Filter Chromosome (optional)")
                    with col2:
                        filter_start = st.number_input("Filter Start (optional)", min_value=0)
                    with col3:
                        filter_end = st.number_input("Filter End (optional)", min_value=0)
                    
                    df = vcf_reader.to_dataframe(
                        chromosome=filter_chrom if filter_chrom else None,
                        start=filter_start if filter_start > 0 else None,
                        end=filter_end if filter_end > 0 else None
                    )
                    
                    st.success(f"Loaded {len(df)} variants")
                    st.dataframe(df, use_container_width=True)
                    
                    if not df.empty:
                        st.subheader("Variant Distribution")
                        
                        chrom_counts = df["chromosome"].value_counts().reset_index()
                        chrom_counts.columns = ["Chromosome", "Count"]
                        
                        fig = px.bar(
                            chrom_counts,
                            x="Chromosome",
                            y="Count",
                            title="Variants per Chromosome"
                        )
                        st.plotly_chart(fig, use_container_width=True)
                    
                    os.unlink(tmp_path)
                    
                except Exception as e:
                    st.error(f"Error parsing VCF: {str(e)}")


st.markdown("---")
st.markdown(
    "<div style='text-align: center; color: gray;'>"
    "Genome Visualization Dashboard | Powered by Ensembl REST API"
    "</div>",
    unsafe_allow_html=True
)
