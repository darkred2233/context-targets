r"""
一键自检脚本：检查 Python 环境依赖，以及 data_raw/ 各层数据就绪状态。
运行方式：
    python scripts/00_check_env.py
"""
from pathlib import Path
import importlib.util

ROOT = Path(__file__).resolve().parent.parent
DATA_RAW = ROOT / "data_raw"

REQUIRED_PKGS = [
    ("pandas", "表格数据处理"),
    ("numpy", "数值计算"),
    ("scipy", "统计检验"),
    ("statsmodels", "回归与多重检验校正"),
    ("sklearn", "交叉验证与 AUC 评测"),
    ("matplotlib", "基础绘图"),
    ("seaborn", "统计可视化"),
    ("openpyxl", "Excel 读写"),
    ("pyarrow", "Parquet 高效读写"),
    ("rdata", "R 数据包 (.rda/.RData) 解析"),
    ("requests", "公开 API/数据下载"),
    ("scanpy", "单细胞数据分析"),
    ("anndata", "单细胞 .h5ad 矩阵读写"),
    ("lifelines", "临床生存分析与 Cox 回归"),
]

LAYERS = [
    ("crispr_depmap", "第1层：DepMap 癌细胞内源 CRISPR 与背景特征"),
    ("crispr_organoid", "第1层：3D 类器官 CRISPR 数据"),
    ("crispr_immune", "第1层：免疫共培养/T细胞公开 CRISPR 筛选"),
    ("drug_perturbation", "第1/4层：CTRP 药敏与药物靶点库"),
    ("single_cell", "第2层：患者单细胞数据 (scRNA-seq)"),
    ("clinical_icb", "第3层：真实临床免疫治疗 (ICB) 队列"),
    ("reference", "通用参考表（基因坐标、阳性对照、SOTA基线）"),
]


def format_size(num_bytes: int) -> str:
    for unit in ["B", "KB", "MB", "GB"]:
        if num_bytes < 1024.0:
            return f"{num_bytes:.1f} {unit}"
        num_bytes /= 1024.0
    return f"{num_bytes:.1f} TB"


def main():
    print("=" * 68)
    print(f"工程根目录: {ROOT}")
    print("=" * 68)

    print("\n[1] Python 依赖检查")
    missing = []
    for pkg, desc in REQUIRED_PKGS:
        ok = importlib.util.find_spec(pkg) is not None
        status = "OK     " if ok else "MISSING"
        print(f"  [{status}] {pkg:<14} - {desc}")
        if not ok:
            missing.append(pkg)
    if missing:
        install_names = ["scikit-learn" if p == "sklearn" else p for p in missing]
        print(f"\n  >>> 建议补装命令: pip install {' '.join(install_names)}")

    print("\n[2] data_raw 各层数据盘点")
    for folder, label in LAYERS:
        p = DATA_RAW / folder
        files = [f for f in sorted(p.rglob("*")) if f.is_file() and not f.name.startswith("README")] if p.exists() else []
        tag = f"已有 {len(files)} 个数据文件" if files else "待放入数据"
        print(f"\n  * {folder:<18} | {label} -> [{tag}]")
        for f in files:
            rel = f.relative_to(p).as_posix()
            print(f"      - {rel:<56} ({format_size(f.stat().st_size)})")

    print("\n" + "=" * 68)
    print("自检完成。")
    print("=" * 68)


if __name__ == "__main__":
    main()