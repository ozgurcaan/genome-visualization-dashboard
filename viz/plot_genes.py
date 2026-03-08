import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.collections import PatchCollection
import plotly.express as px
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import pandas as pd
from typing import List, Dict, Optional
import numpy as np


def plot_gene_structure(
    gene_data: Dict,
    transcripts: List[Dict],
    figsize: tuple = (12, 4),
    title: Optional[str] = None
) -> plt.Figure:
    fig, ax = plt.subplots(figsize=figsize)
    
    gene_start = gene_data.get("start", 0)
    gene_end = gene_data.get("end", 0)
    gene_strand = gene_data.get("strand", 1)
    
    gene_length = gene_end - gene_start
    
    ax.add_patch(patches.Rectangle(
        (gene_start, 0.4),
        gene_length,
        0.2,
        facecolor="#4CAF50",
        edgecolor="#2E7D32",
        linewidth=2
    ))
    
    for i, transcript in enumerate(transcripts):
        y_pos = 0.7 - (i * 0.25)
        
        exon_starts = []
        exon_ends = []
        for exon in transcript.get("Exon", []):
            exon_starts.append(exon.get("start", 0))
            exon_ends.append(exon.get("end", 0))
        
        for start, end in zip(exon_starts, exon_ends):
            exon_length = end - start
            ax.add_patch(patches.Rectangle(
                (start, y_pos),
                exon_length,
                0.15,
                facecolor="#2196F3",
                edgecolor="#1565C0",
                linewidth=1.5
            ))
        
        if exon_starts:
            introns = []
            prev_end = exon_starts[0]
            for start in exon_starts[1:]:
                if prev_end < start:
                    introns.append((prev_end, start))
                prev_end = start
            
            for intron_start, intron_end in introns:
                ax.plot(
                    [intron_start, intron_end],
                    [y_pos + 0.075, y_pos + 0.075],
                    color="#90A4AE",
                    linewidth=1
                )
    
    ax.set_xlim(gene_start - gene_length * 0.05, gene_end + gene_length * 0.05)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Genomic Position (bp)")
    ax.set_yticks([])
    
    if title:
        ax.set_title(title)
    else:
        gene_name = gene_data.get("display_name", gene_data.get("id", "Gene"))
        ax.set_title(f"Gene Structure: {gene_name}")
    
    return fig


def plot_variant_track(
    variants: List[Dict],
    chromosome: str,
    start: int,
    end: int,
    figsize: tuple = (12, 3)
) -> plt.Figure:
    fig, ax = plt.subplots(figsize=figsize)
    
    ax.axhline(y=0.5, color="#E0E0E0", linewidth=1)
    
    colors = {"SNP": "#E91E63", "INS": "#FF9800", "DEL": "#9C27B0"}
    
    for variant in variants:
        pos = variant.get("start", 0)
        alleles = variant.get("alleles", [])
        ref = alleles[0] if alleles else ""
        alt = alleles[1] if len(alleles) > 1 else ""
        
        if not ref or not alt:
            vtype = "SNP"
        elif len(ref) > len(alt):
            vtype = "DEL"
        elif len(alt) > len(ref):
            vtype = "INS"
        else:
            vtype = "SNP"
        
        color = colors.get(vtype, "#607D8B")
        
        ax.scatter(pos, 0.5, c=color, s=50, marker="|", zorder=5)
    
    ax.set_xlim(start, end)
    ax.set_ylim(0.3, 0.7)
    ax.set_xlabel(f"Position on {chromosome} (bp)")
    ax.set_yticks([])
    ax.set_title(f"Variant Track ({len(variants)} variants)")
    
    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], marker='|', color='w', markerfacecolor=colors["SNP"], 
               markersize=10, label='SNP'),
        Line2D([0], [0], marker='|', color='w', markerfacecolor=colors["INS"], 
               markersize=10, label='Insertion'),
        Line2D([0], [0], marker='|', color='w', markerfacecolor=colors["DEL"], 
               markersize=10, label='Deletion'),
    ]
    ax.legend(handles=legend_elements, loc="upper right", fontsize=8)
    
    return fig


def plot_interactive_genes(
    genes: pd.DataFrame,
    chromosome: str,
    start: int,
    end: int
) -> go.Figure:
    fig = make_subplots(
        rows=2, cols=1,
        row_heights=[0.7, 0.3],
        vertical_spacing=0.1,
        subplot_titles=(f"Genes on {chromosome}:{start}-{end}", "Variant Density")
    )
    
    for _, gene in genes.iterrows():
        gene_start = gene.get("start", 0)
        gene_end = gene.get("end", 0)
        gene_strand = gene.get("strand", 1)
        
        fig.add_trace(
            go.Scatter(
                x=[gene_start, gene_end],
                y=[1, 1],
                mode="lines",
                line=dict(color="#4CAF50", width=10),
                name=gene.get("display_name", gene.get("id", "Gene")),
                hovertemplate=(
                    f"<b>{gene.get('display_name', 'Gene')}</b><br>"
                    f"Start: {gene_start:,}<br>"
                    f"End: {gene_end:,}<br>"
                    f"Strand: {'+' if gene_strand == 1 else '-'}<extra></extra>"
                )
            ),
            row=1, col=1
        )
    
    bin_size = (end - start) // 20
    positions = list(range(start, end, bin_size))
    
    fig.update_xaxes(title_text="Position (bp)", row=2, col=1)
    fig.update_yaxes(title_text="Count", row=2, col=1)
    
    fig.update_layout(
        height=500,
        showlegend=True,
        hovermode="x unified"
    )
    
    return fig


def plot_variant_density(
    variants: List[Dict],
    chromosome: str,
    start: int,
    end: int,
    bins: int = 50
) -> go.Figure:
    if not variants:
        fig = go.Figure()
        fig.add_annotation(
            text="No variants in this region",
            xref="paper", yref="paper",
            x=0.5, y=0.5,
            showarrow=False
        )
        return fig
    
    positions = [v.get("start", 0) for v in variants]
    
    fig = go.Figure()
    
    fig.add_trace(go.Histogram(
        x=positions,
        nbinsx=bins,
        marker_color="#2196F3",
        name="Variants"
    ))
    
    fig.update_layout(
        title=f"Variant Density - {chromosome}:{start}-{end}",
        xaxis_title="Position (bp)",
        yaxis_title="Variant Count",
        height=300
    )
    
    return fig
