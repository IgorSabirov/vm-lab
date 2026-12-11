from pathlib import Path
import csv,gzip
base=Path(__file__).resolve().parent/'src'
with gzip.open(base/'degrees.csv.gz','rt') as degrees, (base/'free_certificates.csv').open() as certs, (base/'start_meta.tsv').open('w') as out:
    for d,c in zip(csv.DictReader(degrees),csv.DictReader(certs),strict=True):
        assert int(d['word_hex'],16)==int(c['word'])
        print(d['free_plus_in'],c['first_block'],file=out)
