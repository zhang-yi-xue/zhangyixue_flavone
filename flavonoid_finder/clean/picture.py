import pandas as pd

# 1. 读取
df = pd.read_excel('/personal/合并初版.xlsx')

# 2. 按 SMILES 去重（保留首次出现的 NUMBER）
df_unique = df.drop_duplicates(subset='SMILES', keep='first')[['NUMBER', 'SMILES']]

# 3. 保存到同目录
out_path = '/personal/合并初版_唯一SMILES.xlsx'
df_unique.to_excel(out_path, index=False)

print(f'唯一 SMILES 已保存至：{out_path}')