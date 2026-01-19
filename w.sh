#!/bin/bash

# ========================================
# Domain-Centric SNP Analysis Pipeline
# Author: Song Xiuling
# Version: 1.0
# ========================================

# 参数设置
PFAM="/ifs1/User/songxiuling/01.project/86/05.disease/03.pyseer/05/CH155_pfam.xls"              # Pfam结构域注释文件
SNPEFF_DB="GCA_025998455.1_ASM2599845v1"  # snpEff数据库
OUT_PREFIX=$3              # 输出文件前缀
GROUP1=$1            # 第一组名称
GROUP2=$2                # 第二组名称
MEM="8g"                           # Java内存设置
bcftools=/share/Software/miniforge3/bin/bcftools
mkdir ${OUT_PREFIX}
cd ${OUT_PREFIX}
# 步骤1: 提取两组样本
echo "=== 提取样本组: $GROUP1 和 $GROUP2 ==="
Rscript /ifs1/User/songxiuling/01.project/86/99.diseaseWGS/07.pyseer/99/selectSample.R $GROUP1 $GROUP2 ${OUT_PREFIX}

# 步骤2: 筛选特定样本
echo "=== 筛选目标样本 ==="
$bcftools view -S "${OUT_PREFIX}_samples.txt" /ifs1/User/songxiuling/01.project/86/99.diseaseWGS/06.PCA/core.vcf -Ov > "${OUT_PREFIX}_samples.vcf"
echo "=== 拆分多等位 + 二等位SNP筛选 + 计算标签 + MAF/MAC/缺失过滤 ==="
$bcftools view -Ou "${OUT_PREFIX}_samples.vcf" \
| $bcftools norm -m -both -Ou \
| $bcftools view -m2 -M2 -v snps -Ou \
| $bcftools +fill-tags -Ou -- -t AC,AN,AF,F_MISSING \
| $bcftools view -i 'AF>=0.01 && AF<=0.99 && F_MISSING<=0.10' -Oz -o "${OUT_PREFIX}.biallelic.maf5.miss10.vcf.gz" 
$bcftools index -t "${OUT_PREFIX}.biallelic.maf5.miss10.vcf.gz"
# 步骤7: 生成相似性矩阵
echo "=== 生成相似性矩阵 ==="
plink --vcf "${OUT_PREFIX}.biallelic.maf5.miss10.vcf.gz" \
    --make-bed \
    --double-id \
    --allow-extra-chr \
    --out "${OUT_PREFIX}_plink"

plink --bfile "${OUT_PREFIX}_plink" \
    --distance square ibs \
    --double-id \
    --allow-extra-chr \
    --out "${OUT_PREFIX}_distance"

echo -ne "\t" > "${OUT_PREFIX}_similarity.tsv"
awk '{printf "%s\t", $2}' "${OUT_PREFIX}_distance.mibs.id" >> "${OUT_PREFIX}_similarity.tsv"
echo >> "${OUT_PREFIX}_similarity.tsv"
paste "${OUT_PREFIX}_distance.mibs.id" "${OUT_PREFIX}_distance.mibs" | awk '{
    printf "%s\t", $2
    for(i=3; i<=NF; i++) printf "%s\t", $i
    printf "\n"
}' >> "${OUT_PREFIX}_similarity.tsv"

# 步骤8: 准备表型文件
#echo "=== 准备表型数据 ==="

# 步骤9: 运行Pyseer
echo "=== 运行Pyseer关联分析 ==="
pyseer --phenotypes "${OUT_PREFIX}_pyseer_pheno.txt" \
    --vcf "${OUT_PREFIX}.biallelic.maf5.miss10.vcf.gz" \
    --similarity "${OUT_PREFIX}_similarity.tsv" \
    --lmm \
    > "${OUT_PREFIX}_pyseer_results.txt"

echo "=== 筛选显著SNP ==="
awk 'BEGIN {OFS="\t"} 
    $1=="variant" || ($4 < 0.01 && $8 != "bad-chisq") {
        print $1,$2,$3,$4,$5,$6,$7
    }' "${OUT_PREFIX}_pyseer_results.txt" | 
    sed '1s/variant/Geneid/' > "${OUT_PREFIX}_significant_snps.txt"
/ifs1/User/yangbinVM/02.Software/miniconda3/bin/Rscript /ifs1/User/songxiuling/01.project/86/99.diseaseWGS/07.pyseer/99/manhan.R ${OUT_PREFIX}_pyseer_results.txt ${OUT_PREFIX}
echo "===建模==="
/ifs1/User/yangbinVM/02.Software/miniconda3/bin/Rscript /ifs1/User/songxiuling/01.project/86/99.diseaseWGS/07.pyseer/99/mlr3_RandomForest_traintest.R "${OUT_PREFIX}_samples.vcf" ${OUT_PREFIX}_pyseer_pheno.txt ${OUT_PREFIX}_significant_snps.txt $GROUP1 $GROUP2
