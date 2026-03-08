import vcf
import pandas as pd
from typing import Optional, List, Dict
from pathlib import Path


class VCFReader:
    def __init__(self, vcf_path: str):
        self.vcf_path = vcf_path
        self.reader = None
    
    def open(self):
        if Path(self.vcf_path).exists():
            self.reader = vcf.Reader(filename=self.vcf_path)
        else:
            raise FileNotFoundError(f"VCF file not found: {self.vcf_path}")
    
    def get_variants_in_region(
        self,
        chromosome: str,
        start: int,
        end: int
    ) -> List[Dict]:
        if not self.reader:
            self.open()
        
        variants = []
        for record in self.reader:
            if (record.CHROM == chromosome and 
                start <= record.POS <= end):
                variants.append({
                    "chromosome": record.CHROM,
                    "position": record.POS,
                    "ref": record.REF,
                    "alt": [str(a) for a in record.ALT],
                    "qual": record.QUAL,
                    "filter": record.FILTER,
                    "info": dict(record.INFO) if record.INFO else {}
                })
        return variants
    
    def to_dataframe(
        self,
        chromosome: Optional[str] = None,
        start: Optional[int] = None,
        end: Optional[int] = None
    ) -> pd.DataFrame:
        if not self.reader:
            self.open()
        
        records = []
        for record in self.reader:
            if chromosome and record.CHROM != chromosome:
                continue
            if start and record.POS < start:
                continue
            if end and record.POS > end:
                continue
            
            records.append({
                "chromosome": record.CHROM,
                "position": record.POS,
                "ref": record.REF,
                "alt": ",".join([str(a) for a in record.ALT]),
                "qual": record.QUAL,
                "filter": record.FILTER
            })
        
        return pd.DataFrame(records)
