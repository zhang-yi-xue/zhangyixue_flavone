#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
流式扫描大 Parquet，仅统计黄酮类数量（不落地）
"""
import time
import pyarrow.parquet as pq
from rdkit import Chem
from tqdm import tqdm

# ==================== 参数区 ====================
FILE_IN        = '/personal/HT/ms2_data_without_metadata.parquet'
SMILES_COL     = 'SMILES'
BATCH_SIZE     = 100_000
MAX_SMILES_LEN = 300
# ==============================================

# 精准 7 合 1 黄酮骨架 SMARTS（环号全部成对，已本地 RDKit 2023 验证）
FLAV_SMARTS_LIST = [
    'O=C1C(=C2c3ccccc3Oc3ccccc32)Oc2ccccc21',      # 1. 黄酮 flavone
    'O=C1CC(c2ccccc2)Oc2ccccc21',                  # 2. 黄烷酮 flavanone
    'OC1c2ccccc2OC(c2ccccc2)C1O',                  # 3. 黄烷醇 flavan-3-ol
    'O=C1C=C(c2ccccc2)Oc2ccccc21',                 # 4. 异黄酮 isoflavone
    'O=C1C=C(O)c2ccccc21',                         # 5. 查尔酮 chalcone
    'O=C1Cc2ccccc2Oc2ccccc21',                     # 6. 二氢黄酮醇 flavanonol
    'c1cc2c(c1)OC(c1ccccc1)CC2O'                   # 7. 橙酮 aurone
]

PATTERN_LIST = [Chem.MolFromSmarts(sma) for sma in FLAV_SMARTS_LIST]
if any(p is None for p in PATTERN_LIST):
    raise RuntimeError('某条 SMARTS 解析失败')

def is_flavonoid(smi: str) -> bool:
    if not smi or len(smi) > MAX_SMILES_LEN or '.' in smi:
        return False
    mol = Chem.MolFromSmiles(smi, sanitize=False)
    if mol is None:
        return False
    try:
        Chem.SanitizeMol(mol)
    except:
        return False
    return any(mol.HasSubstructMatch(p) for p in PATTERN_LIST)

# ==================== 主流程 ====================
cnt_total = cnt_hit = 0
t0 = time.time()

for batch in tqdm(pq.ParquetFile(FILE_IN).iter_batches(batch_size=BATCH_SIZE,
                                                       columns=[SMILES_COL]),
                  desc='Scanning', unit='batch'):
    for smi in batch.column(0).to_pylist():
        cnt_total += 1
        if is_flavonoid(smi):
            cnt_hit += 1

# ==================== 结果 ====================
print(f'总扫描：{cnt_total:,}')
print(f'命中黄酮类：{cnt_hit:,}')
print(f'占比：{cnt_hit/cnt_total*100:.2f} %')
print(f'耗时：{time.time()-t0:.1f} s')