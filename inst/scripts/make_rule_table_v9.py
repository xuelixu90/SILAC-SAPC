# -*- coding: utf-8 -*-
"""生成蛋白冠分类规则 v9 条件规则表 (xlsx)."""
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

OUT = r"F:\WYF\NP_1\提交\蛋白冠分类规则_v9_HHB不限制_20261204.xlsx"

wb = Workbook()

hdr_fill = PatternFill("solid", fgColor="1F4E79")
hdr_font = Font(bold=True, color="FFFFFF", size=11)
thin = Side(style="thin", color="999999")
border = Border(left=thin, right=thin, top=thin, bottom=thin)
wrap = Alignment(wrap_text=True, vertical="top", horizontal="left")
center = Alignment(wrap_text=True, vertical="center", horizontal="center")

fills = {
    "acq": PatternFill("solid", fgColor="C6EFCE"),
    "sc":  PatternFill("solid", fgColor="BDD7EE"),
    "unc": PatternFill("solid", fgColor="D9D9D9"),
    "amb": PatternFill("solid", fgColor="FCE4D6"),
}

def style_sheet(ws, widths, n_rows):
    for i, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(i)].width = w
    for c in ws[1]:
        c.fill = hdr_fill; c.font = hdr_font; c.alignment = center; c.border = border
    for row in ws.iter_rows(min_row=2, max_row=n_rows, max_col=len(widths)):
        for c in row:
            c.alignment = wrap; c.border = border
    ws.freeze_panes = "A2"

# ---------------- Sheet 1: 分类规则 ----------------
ws = wb.active
ws.title = "分类规则"
ws.append(["情况", "对照模式（3次重复）", "生物学解读", "分类分支",
           "实验组（DGEV-PC）条件", "统计与基线处理", "不满足时去向", "备注"])
rows = [
[1, "000 / 00H / 00L / 00B（有信号重复 ≤1 次）",
 "对照几乎无检出：不可靠的单次信号，无基线",
 "Acquired-only",
 "① H>0 的重复 ≤1 个；② 主导重复（L/(L+H)≥0.7）≥2 个；③ 肽段：L1=≥2 重复各 ≥2 unique peptides；L2=≥2 重复各 ≥1 且不满足 L1",
 "不计算 p0 / excess / 置信（无可靠对照基线）；target 光占比 = 主导重复中位数",
 "→ Control_absent_other",
 "H 约束（条件①）防止对照无信号但实验组 H 大量检出的矛盾情形"],
[2, "HHH / HH0 / HHB（≥2 个 H-only，HHB 不做额外限制）",
 "对照 H 主导：EV 内源性蛋白，H 基线可靠、L 基线缺失",
 "Acquired-only",
 "① 宽松主导重复（L/(L+H)≥0.1）≥2 个；② 肽段 L1/L2 同上；③ 无 H 约束",
 "同情况 1，不计算 p0 / excess；主导集合用宽松阈值 0.1",
 "→ Control_absent_other",
 "可选变体：HHB 的 B 重复 H/(H+L)<0.95 时归情况 4（见'方案变体对比'，当前标准不启用）"],
[3, "BBB / BBH / BBL / BB0（B 重复 ≥2 个）",
 "对照双通道检出 ≥2 次：唯一可做来源校正的情形",
 "Source-corrected",
 "资格：合格重复（L>0，H≥0）≥2 个；支持：3 个合格→≥2 个 excess 支持；2 个合格→2 个支持；肽段 L1/L2 按合格重复计",
 "基线与 p0 = 对照 paired 重复（L>0 且 H>0）中位数；excess = 实验组光占比中位数 − 基线；阈值 high=max(0.05,3σ)、medium=max(0.05,2σ)，σ=max(对照稳健SD, 0.02)；excess≥high 且支持达标且血清占比 CV≤0.50 → high；≥medium 且支持达标 → medium；有肽段的弱信号 → single-peptide candidate；excess≤0 → Likely_residual；其余 → Ambiguous",
 "→ Ambiguous / Likely_residual",
 "统计仅在 paired 重复上（paired-only 口径）；L-only 重复只参与资格与肽段计数，不参与统计"],
[4, "其余全部对照模式：LLL/LLB/LL0（L-only ≥2）；0LH/LHB/LLH/LHH/HHL/HLB（H、L 混杂）；0HB/0LB（1 个 B + 1 个单通道）",
 "标记失败（L 主导）/ 标记冲突（H、L 并存）/ 无可靠重复——对照基线在三种情形下都无意义",
 "Unclassified",
 "— 不做实验组判定",
 "— 不产生任何统计量",
 "—",
 "旧版曾对 L 主导与 1B+单通道按 Source-corrected 计算（Likely_residual 等为基线失真伪结论）"],
]
for r in rows:
    ws.append(r)
for i in range(2, 6):
    tag = "acq" if ws.cell(i, 4).value == "Acquired-only" else (
        "unc" if str(ws.cell(i, 4).value).startswith("Unclassified") else "sc")
    ws.cell(i, 4).fill = fills[tag]
style_sheet(ws, [6, 30, 26, 16, 44, 50, 22, 40], 6)

# ---------------- Sheet 2: 阈值与参数 ----------------
ws2 = wb.create_sheet("阈值与参数")
ws2.append(["类别", "参数", "取值", "说明"])
params = [
["主导阈值", "case1 主导比 L/(L+H)", "≥0.7", "严格主导集合（对照无信号情形）"],
["", "case2 宽松主导比 L/(L+H)", "≥0.1", "宽松主导集合（对照 H 主导情形）"],
["", "case2 HHB 门控：B 重复 H/(H+L)", "不启用（HHB 不限制）", "可选变体：0.95 或 0.90，不满足则对照归情况 4"],
["H 约束", "case1 实验组 H>0 重复数", "≤1", "case2 无 H 约束"],
["重复数", "最少有效/合格重复（min_valid_reps）", "默认 2（可选）", "参数可调：如设 3，则资格、肽段、Acq 主导门槛全部提高；示例（4-9组）：设 3 时 primary 103→57"],
["重复数", "实验重复数（n_replicates）", "默认 3（可选）", "声明实验设计的重复数；支持规则分档边界随之自适应（设为 2 的实验全部按严格档计）"],
["支持数", "有效重复 ≥ min(3, n_replicates) 时", "≥2 个 excess 支持", "支持 = 单重复 excess 过相应阈值"],
["", "有效重复 = 2（最低档）时", "2 个 excess 支持", "支持数两档默认均为 2，即不随重复数缩放"],
["阈值", "high 阈值", "max(0.05, 3×σ)", "σ=max(对照 paired 光占比稳健SD, 0.02)"],
["", "medium 阈值", "max(0.05, 2×σ)", ""],
["置信", "high confidence 额外要求", "血清占比 CV ≤ 0.50", "medium 无 CV 要求"],
["肽段", "Level 1", "≥2 个重复各 ≥2 unique peptides", "case1/2 按主导重复计；case6 按合格重复计"],
["", "Level 2", "≥2 个重复各 ≥1 unique peptide（不满足 L1）", ""],
["基线", "对照基线光占比", "对照 paired 重复中位数", "case6 对照必有 ≥2 个 B，paired 必然 ≥2"],
["", "p0（对照重通道占比）", "对照 paired 重复中位数", "用于血清占比换算；0<p0<1 时有效"],
["统计口径", "统计重复集", "paired（L>0 且 H>0）", "口径 B：资格与肽段用 L>0,H≥0；统计用 paired"],
["分类输出", "primary_serum", "Acq L1/L2 + SC high/medium 共 4 类", "single candidate 等不计入 primary"],
]
for p in params:
    ws2.append(p)
style_sheet(ws2, [12, 34, 34, 48], 17)

# ---------------- Sheet 3: 方案变体对比 ----------------
ws3 = wb.create_sheet("方案变体对比")
ws3.append(["方案", "HHB 门控", "case2 阈值", "case6 统计口径",
            "1-3组", "10-12组", "4-9组", "UCEVPC组", "结果目录"])
variants = [
["HHB 门控 0.95（旧基准）", "0.95", "0.1", "paired-only",
 27, 329, 103, 135, "results_v9hhb-0.95_case2-0.1_case1约束H_5284"],
["HHB 放宽到 0.90", "0.90", "0.1", "paired-only",
 27, 329, 104, 135, "results_v9hhb-0.90_case2-0.1_case1约束H_5284"],
["HHB 不限制（当前标准）", "无", "0.1", "paired-only",
 29, 334, 108, 150, "results_v9hhb-无_case2-0.1_case1约束H_5284"],
["case2 旧阈值 0.7", "0.95", "0.7", "paired-only",
 27, 306, 84, 116, "results_v9hhb-0.95_case2-0.7_case1约束H_5284"],
["case6 统计含 H0 变体（HHB 0.95）", "0.95", "0.1", "含 H=0（L>0，H≥0）",
 30, 329, 104, 135, "results_v9hhb-0.95_case2-0.1_case1约束H_统计含H0_5284"],
["组合：HHB 不限制 + 统计含 H0", "无", "0.1", "含 H=0（L>0，H≥0）",
 32, 334, 109, 150, "results_v9hhb-无_case2-0.1_case1约束H_统计含H0_5284"],
]
for v in variants:
    ws3.append(v)
for i in range(2, 8):
    ws3.cell(i, 4).fill = fills["amb"] if "含 H=0" in str(ws3.cell(i, 4).value) else fills["sc"]
    if "无" == str(ws3.cell(i, 2).value):
        ws3.cell(i, 2).fill = fills["amb"]
style_sheet(ws3, [26, 10, 12, 18, 8, 10, 8, 10, 46], 8)
ws3.append([])
ws3.append(["注：数字为各组 primary_serum 蛋白数（5284 蛋白口径，对照均为 UCEV）；"
            "各方案其余规则完全一致（case3/4/5→Unclassified、case6 规则、肽段 L1/L2）。"])

# ---------------- Sheet 4: 类别说明 ----------------
ws4 = wb.create_sheet("类别说明")
ws4.append(["类别", "含义", "计入 primary"])
cats = [
["Acquired-only (Level 1/2)", "对照无基线（情况1/2），实验组凭自身 L 主导 + 肽段证据独立判为血清获得性来源", "是"],
["Source-corrected, high confidence", "情况6，excess≥high 阈值、支持数达标、血清占比 CV≤0.50", "是"],
["Source-corrected, medium confidence", "情况6，excess≥medium 阈值且支持数达标", "是"],
["Source-corrected, single-peptide strong/candidate", "情况6，有肽段证据的弱量化信号", "否"],
["Unclassified", "对照标记失败/冲突（情况3/4/5）：对照基线无意义，不做任何定量结论", "否"],
["Likely_residual", "情况6，excess≤0：实验组信号不超过对照本底，可能只是残留天然蛋白冠", "否"],
["Ambiguous", "进了定量分支但证据不足以归入以上任何类别", "否"],
["Control_absent_other", "对照属情况1/2 但实验组不满足 Acquired-only 条件（含肽段不足、主导重复<2 等）", "否"],
["Target_group_missing", "实验组合格重复 <2，连资格线都未达到", "否"],
]
for c in cats:
    ws4.append(c)
style_sheet(ws4, [40, 70, 12], 10)

wb.save(OUT)
print("saved:", OUT)
