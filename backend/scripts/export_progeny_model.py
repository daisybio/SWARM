"""Export the human PROGENy model (top 100 genes/pathway) from decoupler to backend/data/progeny_model_human.csv.
Needs internet (OmniPath). Run: ~/.conda/envs/mybase/bin/python backend/scripts/export_progeny_model.py
Tested with decoupler 2.1.4; columns source,target,weight,p_value (p_value = decoupler 'padj')."""
from pathlib import Path
import decoupler as dc

out = Path(__file__).resolve().parents[1] / "data" / "progeny_model_human.csv"
df = dc.op.progeny(organism="human", top=100).rename(columns={"padj": "p_value"})
df[["source", "target", "weight", "p_value"]].to_csv(out, index=False)
print(out, df.shape)
