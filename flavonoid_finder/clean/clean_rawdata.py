#!/usr/bin/env python3
# /personal/b.py
from rdkit import Chem

# 4 条宽松黄酮母核
pats = [Chem.MolFromSmarts(p) for p in [
    # 1. 黄酮/黄酮醇（允许 OH/OCH3 等任意取代）
    "c1cc(-c2cc(=O)c3ccccc3o2)ccc1",
    # 2. 异黄酮（3-位碳连芳基）
    "c1cc(-c2coc3ccccc23)ccc1",
    # 3. 查尔酮（C6-C3-C6 开放）
    "c1cc(C(=O)C=Cc2ccccc2)ccc1",
    # 4. 二氢黄酮/黄烷酮（C2 饱和）
    "c1cc(-c2ccoc3ccccc23)ccc1",
    # 5. 黄烷-3-醇（C2,C3 饱和，C3 带 OH）
    "c1cc(-c2c(O)cc3ccccc3o2)ccc1",
    # 6. 黄烷-4-醇（C4 带 OH）
    "c1cc(-c2cc(O)c3ccccc3o2)ccc1",
    # 7. 花青素母体（苯并吡喃鎓盐，带正电荷）
    "c1cc(-c2cc(O)cc3ccccc3o2)ccc1",
    # 8. 双黄酮（C–C 或 C–O–C 连接，宽松）
    "c1cc(-c2cc(=O)c3cc(-c4cc(=O)c5ccccc5o4)ccc3o2)ccc1",
    # 9. 甲氧基/羟基黄酮衍生物（再放宽）
    "c1c(O)c(-c2cc(=O)c3ccccc3o2)ccc1",
    "c1c(OC)c(-c2cc(=O)c3ccccc3o2)ccc1",
    # 10. 吡喃环上带烯烃（多烯黄酮）
    "c1cc(-c2cc(=O)c3ccccc3o2)cc(C=C)c1",
    # 11. 黄烷-3,4-二醇
    "c1cc(-c2c(O)c(O)cc3ccccc3o2)ccc1",
    # 12. 异黄烷（B 环移到 4-位，C3 饱和）
    "c1cc(-c2ccoc3ccccc23)cc1"
]]

cnt_total = 0
cnt_hit   = 0

with open("rawdata/clean.txt") as f:
    next(f)          # 跳过表头
    for line in f:
        if line.strip() == "":
            continue
        smi = line.split()[1]
        mol = Chem.MolFromSmiles(smi)
        cnt_total += 1
        if mol and any(mol.HasSubstructMatch(p) for p in pats):
            cnt_hit += 1

print(f'总扫描 SMILES：{cnt_total}')
print(f'黄酮命中数：{cnt_hit}')
print(f'占比：{cnt_hit/cnt_total*100:.2f} %')
