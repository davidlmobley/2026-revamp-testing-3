"""Convert three drugs to SMILES, SDF and PDB; re-read each file and report."""
from pathlib import Path
import rdkit
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

DRUGS = {
    "ibuprofen": "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
    "fluoxetine_HCl": "CNCCC(Oc1ccc(cc1)C(F)(F)F)c1ccccc1.Cl",
    "esomeprazole": "COc1ccc2[nH]c(nc2c1)[S@@](=O)Cc1ncc(C)c(OC)c1C",
}
OUT = Path(__file__).parent / "converted"

def embed(h):
    """Embed and relax each fragment alone, then space them along x.

    Embedding a salt as one Mol can overlap its fragments, and PDB readers
    then infer false bonds. The separation (5 A gap) is arbitrary.
    """
    conf = Chem.Conformer(h.GetNumAtoms())
    conf.Set3D(True)
    xmax = None
    maps = []
    frags = Chem.GetMolFrags(h, asMols=True, fragsMolAtomMapping=maps)
    for f, idx in zip(frags, maps):
        assert AllChem.EmbedMolecule(f, randomSeed=42) == 0
        if AllChem.MMFFHasAllMoleculeParams(f):
            assert AllChem.MMFFOptimizeMolecule(f, maxIters=5000) == 0
        else:
            print("  no MMFF parameters, not minimised:", Chem.MolToSmiles(Chem.RemoveHs(f)))
        xyz = f.GetConformer().GetPositions()
        if xmax is not None:
            xyz[:, 0] += xmax + 5.0 - xyz[:, 0].min()
        xmax = xyz[:, 0].max()
        for i, r in zip(idx, xyz):
            conf.SetAtomPosition(i, r.tolist())
    h.RemoveAllConformers()
    h.AddConformer(conf)

def report(label, m):
    explicit = m.GetNumAtoms()
    total = Chem.AddHs(m).GetNumAtoms()
    n = Chem.RemoveHs(m)
    Chem.AssignStereochemistry(n, cleanIt=True, force=True)
    st = [(f"{n.GetAtomWithIdx(i).GetSymbol()}{i}", c) for i, c in
          Chem.FindMolChiralCenters(n, includeUnassigned=True, useLegacyImplementation=False)]
    print(f"  {label:22s} MW={Descriptors.MolWt(m):.3f} {CalcMolFormula(m)} "
          f"heavy={m.GetNumHeavyAtoms()} explicit={explicit} total={total} "
          f"frags={len(Chem.GetMolFrags(m))} stereo={st}\n      {Chem.MolToSmiles(n)}")

def convert(name, m):
    """Write SMILES, SDF and PDB for a fully specified molecule; re-read each."""
    print(name)
    smi, sdf, pdb = (OUT / f"{name}.{e}" for e in ("smi", "sdf", "pdb"))
    smi.write_text(f"{Chem.MolToSmiles(m)} {name}\n")
    h = Chem.AddHs(m)
    h.SetProp("_Name", name)
    embed(h)
    with Chem.SDWriter(str(sdf)) as w:
        w.write(h)
    Chem.MolToPDBFile(h, str(pdb))

    back = {
        "SMILES": Chem.MolFromSmiles(smi.read_text().split()[0]),
        "SDF": Chem.MolFromMolFile(str(sdf), removeHs=False),
        "PDB": Chem.MolFromPDBFile(str(pdb), removeHs=False),
    }
    for label, b in back.items():
        report(label, b)
        assert Chem.MolToSmiles(Chem.RemoveHs(b)) == Chem.MolToSmiles(m), (name, label)
    # coordinates only: no CONECT records, as in many real PDB files
    block = "\n".join(l for l in pdb.read_text().splitlines() if not l.startswith("CONECT"))
    p = Chem.MolFromPDBBlock(block, removeHs=False)
    report("PDB, no CONECT", p) if p else print("  PDB, no CONECT: failed to parse")

print("RDKit", rdkit.__version__)
OUT.mkdir(exist_ok=True)
for name, smi in DRUGS.items():
    m = Chem.MolFromSmiles(smi)
    isomers = list(EnumerateStereoisomers(m))  # unspecified centres only
    if len(isomers) == 1:
        convert(name, m)
        continue
    # Input as given: SMILES only, since a 3D file would imply one enantiomer
    (OUT / f"{name}.smi").write_text(f"{Chem.MolToSmiles(m)} {name}\n")
    for iso in isomers:
        iso = Chem.MolFromSmiles(Chem.MolToSmiles(iso))
        codes = "".join(c for _, c in Chem.FindMolChiralCenters(iso, useLegacyImplementation=False))
        convert(f"{name}_{codes}", iso)
