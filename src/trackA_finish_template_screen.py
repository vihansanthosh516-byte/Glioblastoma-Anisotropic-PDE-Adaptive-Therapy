"""Enumerate additional references, page walks and triage flags for the template proposal."""
from pathlib import Path
import trackA_finish_screen as screen

ROOT=Path(__file__).resolve().parents[1]
if __name__=='__main__':
    screen.OUT=ROOT/'output'/'trackA_finish_template_search.json'
    screen.FILE=ROOT/'output'/'trackA_finish_template_screen.json'
    screen.CITES=[]
    screen.checks.update({
        'joint expression and copy estimates': [r'expression|transcriptom|RNA.seq',r'copy.number|CNV|CNA',r'joint|mixture|conditional|multi.?task|multi.?label|infer|predict|hidden markov'],
        'partial or complete loss': [r'9p21|CDKN2|MTAP',r'deletion|partial|intragenic'],
        'template or auxiliary supervision':[r'template|co.occurrence|multi.task|multi.label|privileged|surrogate|joint distribution|nearest neighbor',r'expression|copy.number|genomic'],
    })
    screen.main()
