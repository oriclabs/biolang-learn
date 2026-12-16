# The databases tutorial with Biopython, and the web addresses of the databases
# it has no module for: the expected output.
# https://biolang.dev/docs/tutorials/databases.html
import json
from urllib.parse import quote
from urllib.request import Request, urlopen

from Bio import Entrez, ExPASy, SwissProt
from Bio.KEGG import REST
from Bio.Seq import Seq


def ask(address):
    """The JSON a web address answers with."""
    with urlopen(Request(address, headers={"Accept": "application/json"})) as answer:
        return json.load(answer)


def summaries(db, ids):
    """NCBI's short descriptions. NCBI asks you to put your address in Entrez.email."""
    with Entrez.esummary(db=db, id=ids, retmode="json") as answer:
        result = json.load(answer)["result"]
    return [result[uid] for uid in result["uids"]]


# Step 1: the gene at NCBI
with Entrez.esearch(db="gene", term="HBB[sym] AND human[orgn]", retmax=5) as answer:
    found = Entrez.read(answer)["IdList"]
for gene in summaries("gene", ",".join(found)):
    print(f"{gene['uid']} {gene['name']} {gene['maplocation']} {gene['description']}")

# Step 2: its place in the genome, from Ensembl
gene = ask("https://rest.ensembl.org/lookup/symbol/human/HBB")
transcript = gene["canonical_transcript"].split(".")[0]
print(f"{gene['id']} chromosome {gene['seq_region_name']}, {'forward' if gene['strand'] == 1 else 'reverse'} strand")
print(f"main transcript {transcript}")

# Step 3: the bases that code for the protein
cds = Seq(ask(f"https://rest.ensembl.org/sequence/id/{transcript}?type=cds")["seq"])
print(f"{len(cds)} bases {cds[:21]} ... {cds[-3:]}")

# Step 4: translate them, and compare with the protein in UniProt
protein = cds.translate(to_stop=True)
with ExPASy.get_sprot_raw("P68871") as answer:
    entry = SwissProt.read(answer)
print(f"{len(protein)} amino acids {protein[:10]} same as UniProt: {'yes' if protein == entry.sequence else 'no'}")

# Step 5: what the protein does
name = entry.description.split("Full=")[1].split(";")[0].split(" {")[0]
print(f"{name}, {entry.organism.split(' (')[0]}")
function = next(text for text in entry.comments if text.startswith("FUNCTION: "))
print(function.removeprefix("FUNCTION: ").split(" {")[0].split(". ")[0].rstrip("."))

# Step 6: change one base, A to T, and translate again
changed = cds[:19] + "T" + cds[20:]
sickle = changed.translate()
print(f"codon 7 {cds[18:21]} to {changed[18:21]}")
print(f"amino acid 7 {protein[6]} to {sickle[6]}")

# Step 7: what Ensembl predicts for the same change in the genome
variant = ask(f"https://rest.ensembl.org/vep/human/hgvs/{quote('11:g.5227002T>A')}")[0]
for effect in variant["transcript_consequences"]:
    if effect["transcript_id"] == transcript:
        print(f"{variant['allele_string']} {', '.join(effect['consequence_terms'])} {effect['impact']}")

# Step 8: what UniProt knows about that place
for feature in entry.features:
    if feature.type == "VARIANT" and (feature.location.start, feature.location.end) == (6, 7):
        print(feature.qualifiers["note"].split("(", 1)[1].removesuffix(")"))

# Step 9: the KEGG pathways the gene is in
for line in REST.kegg_link("pathway", "hsa:3043").read().splitlines():
    pathway = line.split("\t")[1].removeprefix("path:")
    name = REST.kegg_get(pathway).read().splitlines()[1]
    print(f"{pathway} {name.removeprefix('NAME').strip()}")

# Step 10: the structure of the changed protein, and the paper that found the difference
structure = ask("https://data.rcsb.org/rest/v1/core/entry/2HBS")
print(f"{structure['struct']['title']}, {structure['rcsb_entry_info']['resolution_combined'][0]} angstrom")
paper = summaries("pubmed", "13369537")[0]
print(f"{paper['source']} {paper['pubdate'][:4]}: {paper['title']}")
