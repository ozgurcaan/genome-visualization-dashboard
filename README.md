# 🧬 Genome Visualization Dashboard

An interactive Streamlit-based dashboard for visualizing genomic data, genes, and variants using the Ensembl REST API.

## Features

- **Gene Search** - Search for genes by name and view detailed information including:
  - Gene location and structure
  - Transcript information
  - Gene metadata

- **Region Browser** - Explore genomic regions with:
  - Interactive gene maps
  - Gene density visualization
  - Region statistics

- **Variant Analysis** - Analyze genetic variants with:
  - Variant track visualization
  - Variant density plots
  - VCF file upload support

## Installation

1. Clone the repository:
```bash
git clone https://github.com/ozgurcaan/genome-visualization-dashboard.git
cd genome-visualization-dashboard
```

2. Create a virtual environment (recommended):
```bash
python -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate
```

3. Install dependencies:
```bash
pip install -r requirements.txt
```

## Usage

Run the Streamlit app:
```bash
streamlit run app.py
```

The dashboard will open in your browser at `http://localhost:8501`.

## Project Structure

```
genome-visualization-dashboard/
├── app.py                    # Main Streamlit application
├── requirements.txt          # Python dependencies
├── data/
│   ├── ensembl_api.py       # Ensembl REST API wrapper
│   └── parse_vcf.py         # VCF file parser
├── viz/
│   └── plot_genes.py        # Visualization functions
└── README.md                # This file
```

## Dependencies

- streamlit >= 1.28.0
- biopython >= 1.81
- pandas >= 2.0.0
- pygenomeviz >= 0.4.4
- matplotlib >= 3.7.0
- plotly >= 5.18.0
- requests >= 2.31.0
- pyvcf3 >= 2.3.0

## Data Sources

This dashboard uses the [Ensembl REST API](https://rest.ensembl.org/) for genomic data.

## License

MIT License

## Author

- **Ozgur Can** - [ozgurcaan](https://github.com/ozgurcaan)
