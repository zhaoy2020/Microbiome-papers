**Table of contents**<a id='toc0_'></a>    
- 1. [Install QIIME2](#toc1_)    
  - 1.1. [Download and install qiime2](#toc1_1_)    
  - 1.2. [Activate conda environment](#toc1_2_)    
- 2. [Set the working station](#toc2_)    
- 3. [Brief introduction of QIIME2](#toc3_)    
- 4. [Upstream analysis](#toc4_)    
  - 4.1. [Import raw Fastq files](#toc4_1_)    
  - 4.2. [Demultiplexing](#toc4_2_)    
    - 4.2.1. [Visualize demultiplexing results](#toc4_2_1_)    
  - 4.3. [Denoising and clustering](#toc4_3_)    
    - 4.3.1. [Denoising](#toc4_3_1_)    
      - 4.3.1.1. [DADA 2](#toc4_3_1_1_)    
        - 4.3.1.1.1. [Quality control and denoising via DADA2](#toc4_3_1_1_1_)    
        - 4.3.1.1.2. [Visualize denoising stats](#toc4_3_1_1_2_)    
      - 4.3.1.2. [Deblur](#toc4_3_1_2_)    
        - 4.3.1.2.1. [Merge paired-end reads to a single file via vsearch plugin](#toc4_3_1_2_1_)    
        - 4.3.1.2.2. [Quality control via quality-filter plugin](#toc4_3_1_2_2_)    
        - 4.3.1.2.3. [Denoising via Deblur](#toc4_3_1_2_3_)    
  - 4.4. [Clustering](#toc4_4_)    
- 5. [Downstream analysis](#toc5_)    
  - 5.1. [Metadata](#toc5_1_)    
  - 5.2. [Filter features table and representative sequences by metadata](#toc5_2_)    
  - 5.3. [Taxonomy classification](#toc5_3_)    
    - 5.3.1. [基于机器学习的分类器（如 classify-sklearn）](#toc5_3_1_)    
    - 5.3.2. [基于共识的搜索方法（如 classify-consensus-vsearch）](#toc5_3_2_)    
    - 5.3.3. [基于比对的工具（如 BLAST）](#toc5_3_3_)    
  - 5.4. [Phylogeny](#toc5_4_)    
  - 5.5. [Identifying an even sampling depth for use in diversity metrics](#toc5_5_)    
    - 5.5.1. [Alpha rarefaction plots](#toc5_5_1_)    
    - 5.5.2. [Beta rarefaction plots](#toc5_5_2_)    
  - 5.6. [Diversity analysis](#toc5_6_)    
    - 5.6.1. [Core metrics with or without phylogenetic tree](#toc5_6_1_)    
    - 5.6.2. [Alpha group significance](#toc5_6_2_)    
  - 5.7. [Fun with feature table](#toc5_7_)    
- 6. [Transform to Markdown](#toc6_)    

<!-- vscode-jupyter-toc-config
	numbering=true
	anchor=true
	flat=false
	minLevel=1
	maxLevel=6
	/vscode-jupyter-toc-config -->
<!-- THIS CELL WILL BE REPLACED ON TOC UPDATE. DO NOT WRITE YOUR TEXT IN THIS CELL -->

# 1. <a id='toc1_'></a>[Install QIIME2](#toc0_)

## 1.1. <a id='toc1_1_'></a>[Download and install qiime2](#toc0_)


```bash
%%bash
# Activate conda environment
source ~/miniconda3/etc/profile.d/conda.sh

# Create conda environment
echo "Create qiime2-amplicon-2024.10 environment ..."
conda env create -n qiime2-amplicon-2024.10 --file ./qiime2-amplicon-2024.10-py310-linux-conda.yml -y
# conda env create -n qiime2-amplicon-2024.10 --file https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.10-py310-linux-conda.yml -y

conda activate qiime2-amplicon-2024.10
conda install ipykernel -y
```

## 1.2. <a id='toc1_2_'></a>[Activate conda environment](#toc0_)


```bash
%%bash
source ~/miniconda3/etc/profile.d/conda.sh

# Activate conda environment
echo "Activate qiime2-amplicon-2024.10 environment ..."
conda activate qiime2-amplicon-2024.10
```

    Activate qiime2-amplicon-2024.10 environment ...


# 2. <a id='toc2_'></a>[Set the working station](#toc0_)
Due to the environment variables are not available in different cells among the whole notebook, we need to first set the environment in Python cell to BASH environment, then bash cell of notebook can get the environment variables from BASH. Finally, we can achieve variable sharing between Python and BASH.


```python
import os 


# set the working station base directory
ws='/bmp/backup/zhaosy/ws/china_16s'
# set the data directory
datas_path=os.path.join(ws, 'datas')

os.environ['ws'] = ws
os.environ['datas_path'] = datas_path
```


```bash
%%bash 
ws='/bmp/backup/zhaosy/ws/china_16s'
datas_path="$ws/datas"
```


```bash
%%bash 
echo $ws
echo $datas_path
```

    /bmp/backup/zhaosy/ws/china_16s
    /bmp/backup/zhaosy/ws/china_16s/datas


# 3. <a id='toc3_'></a>[Brief introduction of QIIME2](#toc0_)


<!-- ![QIIME2](./Pic/overview.png) -->

<img src=./Pic/overview.png width=50% height=50%>

# 4. <a id='toc4_'></a>[Upstream analysis](#toc0_)

## 4.1. <a id='toc4_1_'></a>[Import raw Fastq files](#toc0_)
The raw fastq files are removed barcode and primer sequences, so we can directly import them.


```bash
%%bash 
#######################################
# Import sequences required by qiime2 from the raw fastq.gz files.
# 导入数据
#######################################
function import_data() {
  local manifest_file=$1
  local output_dir=$2
  local output_name=$3
  mkdir -p $output_dir
  qiime tools import \
    --type SampleData[PairedEndSequencesWithQuality] \
    --input-path $manifest_file \
    --output-path ${output_dir}/${output_name}.qza \
    --input-format PairedEndFastqManifestPhred33V2
}

# import_data "${datas_path}/manifest.txt" "${datas_path}/001_input_sequences" "paired-end-demux"
```

## 4.2. <a id='toc4_2_'></a>[Demultiplexing](#toc0_)


<!-- ![Demultiplexing](./Pic/derep-denoise.png) -->

<img src=./Pic/derep-denoise.png width=50% height=50%>

This step usually completed by the sequencing platform.


```bash
%%bash
echo "Demultiplexing ..."
qiime demux --help
```

    Demultiplexing ...
    Usage: qiime demux [OPTIONS] COMMAND [ARGS]...
    
      Description: This QIIME 2 plugin supports demultiplexing of single-end and
      paired-end sequence reads and visualization of sequence quality information.
    
      Plugin website: https://github.com/qiime2/q2-demux
    
      Getting user support: Please post to the QIIME 2 forum for help with this
      plugin: https://forum.qiime2.org
    
    Options:
      --version            Show the version and exit.
      --example-data PATH  Write example data and exit.
      --citations          Show citations and exit.
      --help               Show this message and exit.
    
    Commands:
      emp-paired                Demultiplex paired-end sequence data generated
                                with the EMP protocol.
      emp-single                Demultiplex sequence data generated with the EMP
                                protocol.
      filter-samples            Filter samples out of demultiplexed data.
      partition-samples-paired  Split demultiplexed sequence data into partitions.
      partition-samples-single  Split demultiplexed sequence data into partitions.
      subsample-paired          Subsample paired-end sequences without
                                replacement.
      subsample-single          Subsample single-end sequences without
                                replacement.
      summarize                 Summarize counts per sample.
      tabulate-read-counts      Tabulate counts per sample


### 4.2.1. <a id='toc4_2_1_'></a>[Visualize demultiplexing results](#toc0_)


```bash
%%bash
#######################################
# 拆分，demultiplexing后可视化结果
# 根据barcode和引物信息去除附加的序列
# 只留下所需的序列数据
# 数据概览
#######################################
function demultiplexed(){
  local input=$1
  local output=$2
  qiime demux summarize \
    --i-data $input \
    --o-visualization $output
}

echo "Visualize demultiplexing results ..."
demultiplexed "${datas_path}/001_input_sequences/paired-end-demux.qza" "${datas_path}/001_input_sequences/paired-end-demux.qzv"
# qiime tools view paired-edn-demux.qzv # 查看结果 (依赖XShell+XManager或其它ssh终端和图形界面软件)
```

    Visualize demultiplexing results ...
    Saved Visualization to: /bmp/backup/zhaosy/ws/china_16s/datas/001_input_sequences/paired-end-demux.qzv


## 4.3. <a id='toc4_3_'></a>[Denoising and clustering](#toc0_)
### 4.3.1. <a id='toc4_3_1_'></a>[Denoising](#toc0_)

#### 4.3.1.1. <a id='toc4_3_1_1_'></a>[DADA 2](#toc0_)

##### 4.3.1.1.1. <a id='toc4_3_1_1_1_'></a>[Quality control and denoising via DADA2](#toc0_)


```bash
%%bash
#######################################
# Denoising and QC filtering
# 可分为dada2和dblur两种降噪方式
# dada2直接输入双端测序数据
# dblur需要提前合并双端序列数据
#######################################
# dada2，质控和降噪，最终获得ASVs
function dada2(){
  local input=$1
  local output_dir=$2
  qiime dada2 denoise-paired \
    --i-demultiplexed-seqs $input \
    --p-trim-left-f 0 \
    --p-trim-left-r 0 \
    --p-trunc-len-f 219 \
    --p-trunc-len-r 230 \
    --o-representative-sequences "${output_dir}/rep-seqs-dada2.qza" \
    --o-table "${output_dir}/table.qza" \
    --o-denoising-stats "${output_dir}/denoising-stats.qza" \
    --p-n-threads 0 \
    --verbose
}

# Denoise with dada2
echo "___________________________________________________"
echo "Denoise with dada2 ..."
mkdir -p "${datas_path}/002_denoise_dada2"
# time dada2 "/bmp/backup/zhaosy/ws/china_16s/paired-end-demux.qza" "${datas_path}/002_denoise_dada2"
```

##### 4.3.1.1.2. <a id='toc4_3_1_1_2_'></a>[Visualize denoising stats](#toc0_)


```bash
%%bash
## Visualize denoising stats
echo "Visualize denoising stats ..."
qiime metadata tabulate \
  --m-input-file "${datas_path}/002_denoise_dada2/denoising-stats.qza" \
  --o-visualization "${datas_path}/002_denoise_dada2/denoising-stats.qzv"

## Visualize feature table
echo "Visualize feature table ..."
qiime feature-table summarize \
  --i-table "${datas_path}/002_denoise_dada2/table.qza" \
  --m-sample-metadata-file "${datas_path}/metadata.txt" \
  --o-visualization "${datas_path}/002_denoise_dada2/table.qzv"

## Visualize representative sequences
echo "Visualize representative sequences ..."
qiime feature-table tabulate-seqs \
  --i-data "${datas_path}/002_denoise_dada2/rep-seqs-dada2.qza" \
  --o-visualization "${datas_path}/002_denoise_dada2/rep-seqs-dada2.qzv"
```

    Visualize denoising stats ...
    Saved Visualization to: /bmp/backup/zhaosy/ws/china_16s/datas/002_denoise_dada2/denoising-stats.qzv
    Visualize feature table ...
    Saved Visualization to: /bmp/backup/zhaosy/ws/china_16s/datas/002_denoise_dada2/table.qzv
    Visualize representative sequences ...
    Saved Visualization to: /bmp/backup/zhaosy/ws/china_16s/datas/002_denoise_dada2/rep-seqs-dada2.qzv


#### 4.3.1.2. <a id='toc4_3_1_2_'></a>[Deblur](#toc0_)

##### 4.3.1.2.1. <a id='toc4_3_1_2_1_'></a>[Merge paired-end reads to a single file via vsearch plugin](#toc0_)


```python
%%Bash
#######################################
# Denoising and QC filtering
# 可分为dada2和dblur两种降噪方式
# dada2直接输入双端测序数据
# dblur需要提前合并双端序列数据
#######################################
# 降噪，2. deblur 续双端合并后输入， 后的 asv
# 双端合并
# 去除非生物序列
function deblur(){
  local input=$1
  local output_dir=$2
  local metadata=$3

  echo "Merge-pair ..."
  qiime vsearch merge-pairs \
    --i-demultiplexed-seqs $1 \
    --o-merged-sequences ${output_dir}/paired-end-demux-joined.qza \
    --o-unmerged-sequences  ${output_dir}/paired-end-demux-unjoined.qza \
    --verbose

  qiime demux summarize \
    --i-data ${output_dir}/paired-end-demux-joined.qza \
    --o-visualization ${output_dir}/paired-end-demux-joined.qzv

  echo "quality-filter q-score ..."
  qiime quality-filter q-score \
    --i-demux ${output_dir}/paired-end-demux-joined.qza  \
    --o-filtered-sequences ${output_dir}/dumux-filtered.qza \
    --o-filter-stats ${output_dir}/demux-filter-stats.qza

  echo "deblur denoise-16s ..."
  qiime deblur denoise-16S \
    --i-demultiplexed-seqs ${output_dir}/dumux-filtered.qza \
    --p-trim-length 150 \
    --o-representative-sequences ${output_dir}/rep-seqs-deblur.qza \
    --o-table ${output_dir}/table-deblur.qza \
    --o-stats ${output_dir}/deblur-stats.qza \
    --p-jobs-to-start 50 \
    --verbose

  qiime deblur visualize-stats \
    --i-deblur-stats ${output_dir}/deblur-stats.qza \
    --o-visualization ${output_dir}/deblur-stats-viz.qzv

  qiime feature-table tabulate-seqs \
    --i-data ${output_dir}/rep-seqs-deblur.qza \
    --o-visualization ${output_dir}/rep-seqs-deblur.qzv

  qiime feature-table summarize \
    --i-table  ${output_dir}/table-deblur.qza \
    --o-visualization  ${output_dir}/table-deblur.qzv \
    --m-sample-metadata-file  $metadata
}

mkdir "${datas_path}/002_denoise_dblur"
# deblur "../paired-end-demux.qza"  "../datas/002_denoise_dblur" "../datas/metadata.txt"
```

##### 4.3.1.2.2. <a id='toc4_3_1_2_2_'></a>[Quality control via quality-filter plugin](#toc0_)


```python

```

##### 4.3.1.2.3. <a id='toc4_3_1_2_3_'></a>[Denoising via Deblur](#toc0_)


```python

```

## 4.4. <a id='toc4_4_'></a>[Clustering](#toc0_)


<!-- ![Clustering](./Pic/clustering.png) -->

<img src=./Pic/clustering.png width=50% height=50%>

# 5. <a id='toc5_'></a>[Downstream analysis](#toc0_)

## 5.1. <a id='toc5_1_'></a>[Metadata](#toc0_)


```bash
%%bash 
# Start downstream analysis of DADA2 results
echo "___________________________________________________"
echo "Downstream analysis of DADA2 results"
echo "Generate summaries of full table and sequence data"

echo "Visualize metadata ..."
qiime metadata tabulate \
  --m-input-file "${datas_path}/metadata.txt" \
  --o-visualization "${datas_path}/metadata.qzv"

# echo "Visualize feature table with metadata ..."
# qiime feature-table summarize \
#   --i-table "${datas_path}/002_denoise_dada2/table.qza" \
#   --m-sample-metadata-file "${datas_path}/metadata.txt" \
#   --o-visualization "${datas_path}/003_downstream_dada2/table.qzv"

# echo "Visualize representative sequences ..."
# qiime feature-table tabulate-seqs \
#   --i-data "${datas_path}/002_denoise_dada2/rep-seqs-dada2.qza" \
#   --o-visualization "${datas_path}/003_downstream_dada2/rep-seqs.qzv"
```

## 5.2. <a id='toc5_2_'></a>[Filter features table and representative sequences by metadata](#toc0_)


```python
%%Bash
mkdir -p "${datas_path}/003_downstream_dada2"

echo "Filter the feature table to the Part study samples ..."
:<<'COMMENT'
筛选出Part不为空的样本, 并保存为table-part.qza，Group很特殊，所以不筛选
where后类似SQL语句，所以Part IS NOT NULL 需要用空格隔开
COMMENT
qiime feature-table filter-samples \
  --i-table "${datas_path}/002_denoise_dada2/table.qza" \
  --m-metadata-file "${datas_path}/metadata.txt" \
  --p-where 'Part IS NOT NULL' \
  --o-filtered-table "${datas_path}/003_downstream_dada2/table-part.qza"

echo "Visualize filtered feature table ..."
qiime feature-table summarize \
  --i-table "${datas_path}/003_downstream_dada2/table-part.qza" \
  --m-sample-metadata-file "${datas_path}/metadata.txt" \
  --o-visualization "${datas_path}/003_downstream_dada2/table-part.qzv"


echo "Filter features from sequence data to reduce runtime of feature annotation ..."
qiime feature-table filter-seqs \
  --i-data "${datas_path}/002_denoise_dada2/rep-seqs-dada2.qza" \
  --i-table "${datas_path}/003_downstream_dada2/table-part.qza" \
  --o-filtered-data "${datas_path}/003_downstream_dada2/rep-seqs-part.qza"

echo "Visualize filtered sequence data ..."
qiime feature-table tabulate-seqs \
  --i-data "${datas_path}/003_downstream_dada2/rep-seqs-part.qza" \
  --o-visualization "${datas_path}/003_downstream_dada2/rep-seqs-part.qzv"
  

echo "Finished filtering feature table and sequence data"
```

## 5.3. <a id='toc5_3_'></a>[Taxonomy classification](#toc0_)


<!-- ![QIIME2 taxonomic classifier](./Pic/taxonomy.png) -->

<img src=./Pic/taxonomy.png width=50% height=50%>

### 5.3.1. <a id='toc5_3_1_'></a>[基于机器学习的分类器（如 classify-sklearn）](#toc0_)
classify-sklearn 方法基于支持向量机（Support Vector Machine, SVM）进行分类。它使用训练好的分类器模型，将查询序列映射到已知的分类体系中。该方法通过特征提取（通常是 k-mer 频率）将序列转换为数值特征，然后利用机器学习算法进行分类。


```bash
%%bash
# Taxonomic annotation of observed sequences
echo "___________________________________________________"
echo "Taxonomic annotation of observed sequences"

## Taxonomy assignment with sklearn classifier
echo "Taxonomy assignment with sklearn classifier ..."
:<<'COMMENT'
使用sklearn分类器进行分类，后续可以自己更改
https://docs.qiime2.org/2024.10/data-resources/ 
COMMENT
qiime feature-classifier classify-sklearn \
  --i-classifier "${datas_path}/gg-13-8-99-515-806-nb-classifier.qza" \
  --i-reads "${datas_path}/003_downstream_dada2/rep-seqs-part.qza" \
  --o-classification "${datas_path}/003_downstream_dada2/taxonomy_sklearn.qza" \
  --p-n-jobs 0 \
  --verbose

echo "Visualize taxonomy assignment ..."
qiime metadata tabulate \
  --m-input-file "${datas_path}/003_downstream_dada2/taxonomy_sklearn.qza" \
  --o-visualization "${datas_path}/003_downstream_dada2/taxonomy_sklearn.qzv"


echo "Generate taxa bar plots ..."
qiime taxa barplot \
  --i-table "${datas_path}/003_downstream_dada2/table-part.qza" \
  --i-taxonomy "${datas_path}/003_downstream_dada2/taxonomy_sklearn.qza" \
  --m-metadata-file "${datas_path}/metadata.txt" \
  --o-visualization "${datas_path}/003_downstream_dada2/taxonomy_sklearn-bar-plots.qzv"
```

    ___________________________________________________
    Taxonomic annotation of observed sequences
    Taxonomy assignment with sklearn classifier ...
    Saved FeatureData[Taxonomy] to: /bmp/backup/zhaosy/ws/china_16s/datas/003_downstream_dada2/taxonomy_sklearn.qza
    Visualize taxonomy assignment ...
    Saved Visualization to: /bmp/backup/zhaosy/ws/china_16s/datas/003_downstream_dada2/taxonomy_sklearn.qzv
    Generate taxa bar plots ...
    Saved Visualization to: /bmp/backup/zhaosy/ws/china_16s/datas/003_downstream_dada2/taxonomy_sklearn-bar-plots.qzv


### 5.3.2. <a id='toc5_3_2_'></a>[基于共识的搜索方法（如 classify-consensus-vsearch）](#toc0_)
使用 VSEARCH 工具进行序列比对，通过多个最佳匹配结果的共识来确定分类注释。这种方法提高了分类的准确性和可靠性，特别适用于多样性较高的样本。


```bash
%%bash
echo "Taxonomy assignment with vsearch ..."
qiime feature-classifier classify-consensus-vsearch \
  --i-query "${datas_path}/003_downstream_dada2/rep-seqs-part.qza" \
  --i-reference-reads "${datas_path}/003_downstream_dada2/rep-seqs-deblur.qza" \
  --i-reference-taxonomy "${datas_path}/003_downstream_dada2/taxonomy_sklearn.qza" \
  --o-classification "${datas_path}/003_downstream_dada2/taxonomy_vsearch.qza" \
  --o-search-results "${datas_path}/003_downstream_dada2/taxonomy_vsearch-search-TOPHits.qza" \
  --p-threads 0 \
  --verbose

```

### 5.3.3. <a id='toc5_3_3_'></a>[基于比对的工具（如 BLAST）](#toc0_)
BLAST 通过全局或局部序列比对，找到最匹配的参考序列，从而进行分类注释。这种方法适用于需要更高比对精度的场景。


```bash
%%bash
echo "Taxonomy assignment with blast ..."
qiime feature-classifier classify-blast \
  --i-query "${datas_path}/003_downstream_dada2/rep-seqs-part.qza" \
  --i-reference-reads "${datas_path}/003_downstream_dada2/rep-seqs-deblur.qza" \
  --i-reference-taxonomy "${datas_path}/003_downstream_dada2/taxonomy_sklearn.qza" \
  --o-classification "${datas_path}/003_downstream_dada2/taxonomy_blast.qza" \
  --verbose

```

### Differential abundance testing with ANCOM-BC


```bash
%%bash 
echo "Differential abundance testing with ANCOM-BC ..."
qiime composition ancombc \
  --i-table "${datas_path}/003_downstream_dada2/table-part.qza" \
  --m-metadata-file "${datas_path}/metadata.txt" \
  --p-formula "Part" \
  --o-differentials "${datas_path}/003_downstream_dada2/diff-table.qza" \
  --verbose

echo "Visualize differential abundance testing with ANCOM-BC ..."
qiime composition da-barplot \
  --i-data "${datas_path}/003_downstream_dada2/diff-table.qza" \
  --p-significance-threshold 0.05 \
  --o-visualization "${datas_path}/003_downstream_dada2/diff-table.qzv" \
  --verbose

```

    /bmp/backup/zhaosy/miniconda3/envs/qiime2-amplicon-2024.10/lib/python3.10/site-packages/q2_composition/_ancombc.py:77: FutureWarning: Series.__getitem__ treating keys as positions is deprecated. In a future version, integer keys will always be treated as labels (consistent with DataFrame behavior). To access a value by position, use `ser.iloc[pos]`
      term_alpha_value = (metadata.get_column(term)


## 5.4. <a id='toc5_4_'></a>[Phylogeny](#toc0_)


<!-- ![QIIME2 phylogenetic tree](./Pic/alignment-phylogeny.png) -->

<img src=./Pic/alignment-phylogeny.png width=50% height=50%>

In order to perform better diversity analysis, we need to build a phylogenetic information firstly.  
Cost time: very long, so we need to run it in the background.

- One step from alignment to tree construction


```bash
%%bash 
# Phylogenetic tree construction
echo "___________________________________________________"
echo "Phylogenetic tree construction"
mkdir -p "${datas_path}/004_dada2_phylogenetic_tree"

## Aligning sequences and building a phylogenetic tree
function qiime_mafft_tree_construction(){
  local input_seqs=$1
  local output_dir=$2
  # 需要更改qiime2-amplicon-2024.5\lib\python3.9\site-packages\q2_alignment\_mafft.py
  # 89 lines:
  # 1. (内存不足) 手动在cmd中添加 --parttree  （当序列数目大于1000000时），程序会自动释放部分内存从而避免内存不足
  # 2. (加快运行) 手动在cmd中添加 --retree 1 或 2 
  # 3. --auto 自动选择最优参数
  echo "One-step from mafft to fasttree ..."
  qiime phylogeny align-to-tree-mafft-fasttree \
    --i-sequences $1 \
    --o-alignment "${output_dir}/aligned-rep-seqs.qza" \
    --o-masked-alignment "${output_dir}/masked-aligned-rep-seqs.qza" \
    --o-tree "${output_dir}/unrooted-tree.qza" \
    --o-rooted-tree "${output_dir}/rooted-tree.qza" \
    --p-n-threads 0 \
    --verbose 
    # --p-parttree \
  
  # echo "One-step from mafft to iqtree ..."
  # qiime phylogeny align-to-tree-mafft-iqtree \
  #   --i-sequences $1 \
  #   --o-alignment "${output_dir}/aligned-rep-seqs.qza" \
  #   --o-masked-alignment "${output_dir}/masked-aligned-rep-seqs.qza" \
  #   --o-tree "${output_dir}/unrooted-tree.qza" \
  #   --o-rooted-tree "${output_dir}/rooted-tree.qza" \
  #   --p-n-threads 0 \
  #   --verbose
}
echo "One-step from mafft to tree construction ..."
# nohup qiime_mafft_tree_construction "${datas_path}/003_downstream_dada2/rep-seqs-part.qza" "${datas_path}/004_dada2_phylogenetic_tree" &

```

- (Alternative) Manual tree construction


```bash
%%bash 
## 退而求其次
## 分别手动利用mafft构建msa，FastTree构建Unrooted-tree，和midroot构建Rooted-tree
## unrooted-tree 用于大多数多样性的计算
## rooted-tree 依赖有根的距离的多样性的计算
function manual_tree_construction(){
  local input_fasta=$1
  local output_dir=$2 
  echo "Manual tree construction ..."
  # 使用mafft构建msa
  mafft --auto --thread 50 $1 > "${output_dir}/aligned-rep-seqs.fasta"
  # 使用FastTree构建unrooted-tree
  FastTree -nt "${output_dir}/aligned-rep-seqs.fasta" > "${output_dir}/unrooted-tree.nwk"
  # 使用midroot构建rooted-tree
  # FastTree -nt "${output_dir}/unrooted-tree.nwk" > "${output_dir}/rooted-tree.nwk"

  # 将fasta文件转换为qza文件
  qiime tools import \
    --input-path "${output_dir}/aligned-rep-seqs.fasta" \
    --output-path "${output_dir}/aligned-rep-seqs.qza" \
    --type 'FeatureData[AlignedSequence]' 

  # 将Unrooted-tree转换为qza文件
  qiime tools import \
    --input-path "${output_dir}/unrooted-tree.fasta" \
    --output-path "${output_dir}/unrooted-tree.qza" \
    --type 'Phylogeny[Unrooted]'

  # 将Rooted-tree转换为qza文件
}
# echo "Manual tree construction ..."
# nohup manual_tree_construction "${datas_path}/003_downstream_dada2/rep-seqs-part.fasta" "${datas_path}/004_dada2_phylogenetic_tree" &
```

## 5.5. <a id='toc5_5_'></a>[Identifying an even sampling depth for use in diversity metrics](#toc0_)


<!-- ![Diversity analysis](./Pic/diversity.png) -->

<img src=./Pic/diversity.png width=50% height=50%>


```bash
%%bash 
# Identifying an even sampling depth for use in diversity metrics
echo "___________________________________________________"
echo "Identifying an even sampling depth for use in diversity metrics"
mkdir -p "${datas_path}/005_dada2_even_sampling_depth"
```

    ___________________________________________________
    Identifying an even sampling depth for use in diversity metrics


### 5.5.1. <a id='toc5_5_1_'></a>[Alpha rarefaction plots](#toc0_)


```bash
%%bash
## Alpha rarefaction plots
echo "Alpha rarefaction plots ..."
qiime diversity alpha-rarefaction \
  --i-table "${datas_path}/003_downstream_dada2/table-part.qza" \
  --o-visualization "${datas_path}/005_dada2_even_sampling_depth/alpha-rarefaction.qzv" \
  --p-metrics chao1 shannon simpson simpson_e \
  --p-max-depth 1000 \
  --m-metadata-file "${datas_path}/metadata.txt" \
  --verbose 
  # --i-phylogeny "${datas_path}/004_dada2_phylogenetic_tree/rooted-tree.qza" \


## Calculate alpha diversity
for metric in chao1 shannon simpson simpson_e
do
  echo "Alpha diversity (${metric}) ..."
  qiime diversity alpha \
    --i-table "${datas_path}/003_downstream_dada2/table-part.qza" \
    --o-alpha-diversity "${datas_path}/005_dada2_even_sampling_depth/alpha-diversity-${metric}.qza" \
    --p-metric ${metric} 

  echo "Visualize alpha diversity (${metric}) ..."
  qiime metadata tabulate \
    --m-input-file "${datas_path}/005_dada2_even_sampling_depth/alpha-diversity-${metric}.qza" \
    --o-visualization "${datas_path}/005_dada2_even_sampling_depth/alpha-diversity-${metric}.qzv"
done
```

### 5.5.2. <a id='toc5_5_2_'></a>[Beta rarefaction plots](#toc0_)


```bash
%%bash
## Beta rarefaction plots
echo "Beta rarefaction plots ..."
qiime diversity beta-rarefaction \
  --i-table "${datas_path}/003_downstream_dada2/table-part.qza" \
  --i-phylogeny "${datas_path}/004_dada2_phylogenetic_tree/rooted-tree.qza" \
  --m-metadata-file "${datas_path}/metadata.txt" \
  --p-sampling-depth 1000 \
  --p-metric braycurtis \
  --p-clustering-method upgma \
  --o-visualization "${datas_path}/005_dada2_even_sampling_depth/beta-rarefaction.qzv"
  # --p-metric unweighted_unifrac weighted_unifrac jaccard braycurtis \


## Calculate beta diversity
for beta_metric in braycurtis jaccard correlation
do
  echo "Beta diversity (${beta_metric}) ..."
  qiime diversity beta \
  --i-table "${datas_path}/003_downstream_dada2/table-part.qza" \
  --o-distance-matrix "${datas_path}/005_dada2_even_sampling_depth/beta-diversity-${beta_metric}.qza" \
  --p-metric ${beta_metric} \
  --p-n-jobs auto

  echo "Visualize beta diversity (${beta_metric}) ..."
  qiime metadata tabulate \
    --m-input-file "${datas_path}/005_dada2_even_sampling_depth/beta-diversity-${beta_metric}.qza" \
    --o-visualization "${datas_path}/005_dada2_even_sampling_depth/beta-diversity-${beta_metric}.qzv"
done
```

## 5.6. <a id='toc5_6_'></a>[Diversity analysis](#toc0_)
```bash
:<<"DIVERSITY"
Alpha 多样性测度
  faith_pd_vector.qza：Faith’s Phylogenetic Diversity（PD），计算序列之间的系统发育距离，以捕捉样本中物种多样性。
  observed_features_vector.qza：观察到的特征数（ASV 或 OTU 数量）。
  shannon_vector.qza：Shannon 指数，测量物种的丰富度和均匀性。
  evenness_vector.qza：均匀度（Pielou’s Evenness），表示物种分布的均匀性。
Beta 多样性测度
  unweighted_unifrac_distance_matrix.qza：非加权 UniFrac 距离矩阵，基于系统发育关系，计算样本间物种的多样性差异。
  weighted_unifrac_distance_matrix.qza：加权 UniFrac 距离矩阵，考虑物种丰度的系统发育差异。
  jaccard_distance_matrix.qza：Jaccard 距离矩阵，基于物种存在/缺失的距离。
  bray_curtis_distance_matrix.qza：Bray-Curtis 距离矩阵，基于物种丰度的差异。
主坐标分析（PCoA）结果
  unweighted_unifrac_pcoa_results.qza、weighted_unifrac_pcoa_results.qza、jaccard_pcoa_results.qza、bray_curtis_pcoa_results.qza：这些文件包含基于上述 Beta 多样性矩阵的主坐标分析（PCoA）结果。
Alpha 和 Beta 多样性组间差异分析
  alpha_diversity_group_significance.qzv：Alpha 多样性组间显著性检验结果，用于检测样本组之间 Alpha 多样性的显著差异。
  beta_diversity_group_significance.qzv：Beta 多样性组间显著性检验结果，检测不同样本组之间 Beta 多样性的显著差异。
DIVERSITY
```

### 5.6.1. <a id='toc5_6_1_'></a>[Core metrics with or without phylogenetic tree](#toc0_)

- One set to calculate core metrics with phylogenetic tree


```bash
%%bash 
# Diversity analysis
echo "___________________________________________________"
echo "Diversity analysis"

## qiime diversity core-metrics-phylogenetic
echo "qiime diversity core-metrics-phylogenetic ..."
# mkdir -p "${datas_path}/006_dada2_diversity_core_metrics_phylogenetic"

qiime diversity core-metrics-phylogenetic \
  --i-table "${datas_path}/003_downstream_dada2/table-part.qza" \
  --i-phylogeny "${datas_path}/004_dada2_phylogenetic_tree/rooted-tree.qza" \
  --m-metadata-file "${datas_path}/metadata.txt" \
  --p-sampling-depth 1000 \
  --p-n-jobs-or-threads auto \
  --output-dir "${datas_path}/006_dada2_diversity_core_metrics_phylogenetic" \
  --verbose
```

- (Alternative) Calculate core metrics without phylogenetic tree


```bash
%%bash 
## qiime diversity core-metrics
echo "qiime diversity core-metrics ..."
mkdir -p "${datas_path}/007_dada2_diversity_core_metrics"

qiime diversity core-metrics \
  --i-table "${datas_path}/003_downstream_dada2/table-part.qza" \
  --p-sampling-depth 1000 \
  --m-metadata-file "${datas_path}/metadata.txt" \
  --p-n-jobs auto \
  --o-rarefied-table "${datas_path}/007_dada2_diversity_core_metrics/rarefied-table.qza" \
  --o-observed-features-vector "${datas_path}/007_dada2_diversity_core_metrics/observed-features-vector.qza" \
  --o-shannon-vector "${datas_path}/007_dada2_diversity_core_metrics/shannon-vector.qza" \
  --o-evenness-vector "${datas_path}/007_dada2_diversity_core_metrics/evenness-vector.qza" \
  --o-jaccard-distance-matrix "${datas_path}/007_dada2_diversity_core_metrics/jaccard-distance-matrix.qza" \
  --o-bray-curtis-distance-matrix "${datas_path}/007_dada2_diversity_core_metrics/bray-curtis-distance-matrix.qza" \
  --o-jaccard-pcoa-results "${datas_path}/007_dada2_diversity_core_metrics/jaccard-pcoa-results.qza" \
  --o-bray-curtis-pcoa-results "${datas_path}/007_dada2_diversity_core_metrics/bray-curtis-pcoa-results.qza" \
  --o-jaccard-emperor "${datas_path}/007_dada2_diversity_core_metrics/jaccard-emperor.qzv" \
  --o-bray-curtis-emperor "${datas_path}/007_dada2_diversity_core_metrics/bray-curtis-emperor.qzv" \
  --verbose
```

### 5.6.2. <a id='toc5_6_2_'></a>[Alpha group significance](#toc0_)


```bash
%%bash 
echo "Diversity analysis with adonis ..."
mkdir -p "${datas_path}/008_dada2_diversity_group_significance"

function diversity_adonis(){
  local distance_matrix=$1
  local metadata_file=$2
  local formula=$3
  local permutations=$4
  local output=$5
  qiime diversity adonis \
    --i-distance-matrix $1 \
    --m-metadata-file $2 \
    --p-formula $3 \
    --p-permutations $4 \
    --o-visualization "${datas_path}/008_dada2_diversity_group_significance/${5}_adonis.qzv" \
    --p-n-jobs 50 \
    --verbose
}
# 计算Part组间差异
# diversity_adonis \
# "${datas_path}/006_dada2_diversity_core_metrics_phylogenetic/bray_curtis_distance_matrix.qza" \
# "${datas_path}/metadata.txt" \
# "Part" \
# 999 \
# "Part_bray_curtis"

# 计算Altitude组间差异
diversity_adonis \
"${datas_path}/006_dada2_diversity_core_metrics_phylogenetic/bray_curtis_distance_matrix.qza" \
"${datas_path}/metadata.txt" \
"Altitude" \
999 \
"Altitude_bray_curtis"

```


```bash
%%bash 
echo "Alpha group significance ..."
qiime diversity alpha-group-significance \
  --i-alpha-diversity "${datas_path}/005_dada2_even_sampling_depth/alpha-diversity-chao1.qza" \
  --m-metadata-file "${datas_path}/metadata.txt" \
  --o-visualization "${datas_path}/006_dada2_diversity_core_metrics_phylogenetic/alpha-group-significance.qzv" \
  --verbose
```

## 5.7. <a id='toc5_7_'></a>[Fun with feature table](#toc0_)


<!-- ![Fun with feature table](./Pic/fun-with-features.png) -->

<img src=./Pic/fun-with-features.png width=50% height=50%>

# 6. <a id='toc6_'></a>[Transform to Markdown](#toc0_)


```bash
%%bash 
source ~/miniconda3/etc/profile.d/conda.sh
conda activate pytorch
jupyter nbconvert --to markdown qiime2_notes.ipynb
```

    
    EnvironmentNameNotFound: Could not find conda environment: pytorch
    You can list all discoverable environments with `conda info --envs`.
    
    

