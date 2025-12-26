import pandas as pd
import os

df = pd.read_excel("flavonoid/data/合并初版.xlsx")

os.makedirs("flavonoid/data/pos", exist_ok=True)
os.makedirs("flavonoid/data/neg", exist_ok=True)

df_pos = df[df["IONMODE"] == "+"]
df_neg = df[df["IONMODE"] == "-"]

df_pos.to_excel("flavonoid/data/pos/合并初版_pos.xlsx", index=False)
df_neg.to_excel("flavonoid/data/neg/合并初版_neg.xlsx", index=False)