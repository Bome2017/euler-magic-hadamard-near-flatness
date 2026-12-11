"""Expand and check every cell-pair covector in the 66 displayed generator coordinates."""
import argparse
import csv
import gzip
import io
import json
from pathlib import Path

def table(cert):
    rows = cert["entry_square_jacobian"]
    direction = cert["tangent_generator_coordinates"]
    generators = cert["generators"]
    stream = io.StringIO()
    write = csv.writer(stream, delimiter="\t", lineterminator="\n")
    write.writerow(["cell_a", "cell_b", *(f"E_{i}_{j}" for i,j in generators)])
    for a,b,_,_,gap in cert["unordered_pair_certificates"]:
        difference = [x-y for x,y in zip(rows[a],rows[b])]
        assert sum(z*v for z,v in zip(difference,direction)) == gap
        write.writerow([a,b,*difference])
    return stream.getvalue().encode("ascii")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    base=Path(__file__).resolve().parent
    result=table(json.loads((base/"paley12_differential.json").read_text()))
    path=base/"comparison-derivatives.tsv.gz"
    if args.write:
        path.write_bytes(gzip.compress(result,compresslevel=9,mtime=0))
    else:
        assert gzip.decompress(path.read_bytes())==result
    print("10,296 exact difference covectors in the 66 generator coordinates.")
