import requests
import pandas as pd
from typing import Optional, List, Dict, Any


class EnsemblAPI:
    BASE_URL = "https://rest.ensembl.org"
    
    def __init__(self, species: str = "homo_sapiens"):
        self.species = species
    
    def _get(self, endpoint: str, params: Optional[Dict] = None) -> Dict:
        url = f"{self.BASE_URL}/{endpoint}"
        headers = {"Content-Type": "application/json"}
        response = requests.get(url, headers=headers, params=params)
        response.raise_for_status()
        return response.json()
    
    def search_gene(self, gene_name: str) -> List[Dict]:
        endpoint = "info/species"
        species_data = self._get(endpoint)
        
        endpoint = f"lookup/symbol/{self.species}/{gene_name}"
        return self._get(endpoint)
    
    def get_gene_by_id(self, gene_id: str) -> Dict:
        endpoint = f"lookup/id/{gene_id}"
        return self._get(endpoint)
    
    def get_gene_sequence(self, gene_id: str) -> str:
        endpoint = "sequence/id"
        data = {"ids": [gene_id]}
        headers = {"Content-Type": "application/json"}
        response = requests.post(
            f"{self.BASE_URL}/{endpoint}",
            headers=headers,
            json=data
        )
        response.raise_for_status()
        result = response.json()
        return result[0].get("seq", "") if result else ""
    
    def get_gene_transcripts(self, gene_id: str) -> List[Dict]:
        endpoint = f"lookup/id/{gene_id}?expand=1"
        data = self._get(endpoint)
        return data.get("Transcript", [])
    
    def get_variants_in_region(
        self,
        chromosome: str,
        start: int,
        end: int,
        species: Optional[str] = None
    ) -> List[Dict]:
        sp = species or self.species
        endpoint = f"overlap/region/{sp}/{chromosome}:{start}-{end}?feature=variation"
        try:
            return self._get(endpoint)
        except Exception as e:
            if "region not found" in str(e).lower():
                return []
            raise
    
    def get_overlap_region(
        self,
        chromosome: str,
        start: int,
        end: int,
        feature_type: str = "gene"
    ) -> List[Dict]:
        endpoint = f"overlap/region/{self.species}/{chromosome}:{start}-{end}?feature={feature_type}"
        return self._get(endpoint)
    
    def get_comparative_species(self) -> List[Dict]:
        endpoint = "info/compara/species"
        return self._get(endpoint)
