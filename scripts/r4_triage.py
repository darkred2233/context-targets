"""Presentation rules for R4. The frozen ranking and route columns stay intact."""

from importlib import import_module

ROUTE_META = {
    "A_research": (
        "Path A · 体外初筛无警报（需体内治疗窗复核）",
        "#00786D",
        "现有初筛未触发警报。短期体外筛选无法评估长寿记忆 T 细胞存活和成体非免疫器官毒性，仍需验证体内治疗窗。",
    ),
    "IUIS_hold": (
        "Path E · 人类遗传免疫缺陷高危（禁全身盲推）",
        "#B22222",
        "虽未触发短期 T 细胞阈值，但命中 IUIS 2024 表 1 或表 2。暂停全身开发优先评估，复核遗传证据和组织特异性风险。遗传缺陷不能直接预测用药毒性。",
    ),
    "C_delivery_review": (
        "Path C · 肿瘤靶向递送复核",
        "#BE5927",
        "原代人 T 细胞筛选提示受损风险，需复核肿瘤选择性递送的可行性和 T 细胞安全窗口。",
    ),
    "TSG_hold": (
        "Path D · 抑癌基因暂缓/限癌种",
        "#7A3E9D",
        "命中OncoKB抑癌/双角色基因注释；全身泛癌种抑制需极其谨慎，可结合特定癌种或改用体外编辑细胞治疗等非全身路径复核（如PTPN2/SOCS1案例）。",
    ),
    "context_review": (
        "Path D · 环境耐受伴随复核",
        "#B87D14",
        "至少一类免疫压力下出现强反向耐受（Max-Z ≥ +2.5）；需先明确目标微环境或配套生物标志物后再推进。",
    ),
    "insufficient_or_gate": (
        "数据/表达门槛未满足",
        "#526980",
        "恶性单细胞检出率<10%、3D类器官依赖未通过或T细胞双读数不全；需补齐区室表达与安全证据。",
    ),
}


CORE_AUTOPHAGY = {
    "ATG9A",
    "ATG101",
    "ATG10",
    "RB1CC1",
    "EI24",
    "ATG12",
    "ATG14",
    "ATG7",
    "EPG5",
    "ATG3",
    "ATG13",
    "WIPI2",
}

COMPLEX_CLUSTER = {
    **dict.fromkeys(CORE_AUTOPHAGY, "巨自噬核心机器 (Autophagy)"),
    **dict.fromkeys(
        ["RNF31", "RBCK1", "TRAF2", "RELA", "IKBKG", "IKBKB", "CHUK", "TNFAIP3", "BIRC2", "RIPK1", "TBK1"],
        "TNF / LUBAC / NF-κB 死亡与炎症轴",
    ),
    **dict.fromkeys(["PTPN2", "SOCS1"], "IFN-JAK-STAT 负调控磷酸酶/SOCS轴"),
    "STUB1": "泛素质量控制 (CHIP/STUB1)",
    "VPS4B": "ESCRT 膜修复机器 (VPS4)",
    # GOLGA6L6 has insufficient evidence for a functional assignment.
    "RAB1B": "ER-高尔基囊泡运输 (RAB1B)",
}

AUTOPHAGY_WARNING = "自噬核心机器（需复核体内记忆 T 细胞与成体器官毒性窗）"


def load_iuis_genes():
    g32 = import_module("32_r4_genetic_safety")
    canonical = g32.mapper()
    genes = set()
    for _no, _disease, defect, _inh in g32.official_tables():
        if defect in {"Unknown", "11q23del", "Del10p13-p14"} or defect.startswith("Large deletion"):
            continue
        gene = canonical(defect.split(" p.")[0])
        if gene:
            genes.add(gene)
    return genes


def effective_path(gene, frozen_path, iuis):
    if frozen_path == "A_research" and gene in iuis:
        return "IUIS_hold"
    return frozen_path


def review_notes(gene, iuis):
    notes = []
    if gene in iuis:
        notes.append("IUIS 免疫缺陷记录" + ("（Vici 综合征）" if gene == "EPG5" else ""))
    if gene in CORE_AUTOPHAGY:
        notes.append(AUTOPHAGY_WARNING)
    return notes
