# Dut (Morus spp.) Genom Analiz Boru Hattı

Ham okumalardan popülasyon genetiği ve karşılaştırmalı genomiğe kadar tüm analizleri
tek bir bash betiğiyle yapar. Her adım bitince işaretlenir; hata olursa aynı komutla
kaldığı yerden devam eder.

## Kurulum
```bash
conda env create -f environment.yml     # veya: mamba env create -f environment.yml
conda activate dut_genom
# BRAKER3 için konteyner önerilir: docker://teambraker/braker3:latest
```

## Hazırlık
```bash
cp samples.tsv.ornek samples.tsv   # örnekleri yazın (TAB ayrılmış)
cp config.sh.ornek  config.sh      # proje ayarları
```
`samples.tsv` sütunları: `sample_id  type  read1  read2` — `type`: `hifi`, `ont`, `illumina`, `rnaseq`.

## Çalıştırma
```bash
./dut_genom_analiz.sh -c config.sh -k               # araç kontrolü
./dut_genom_analiz.sh -c config.sh                  # tüm adımlar
./dut_genom_analiz.sh -c config.sh -s 12_map,13_variant
./dut_genom_analiz.sh -c config.sh -f 07_eval       # 07'den sona
./dut_genom_analiz.sh -c config.sh -s 13_variant -F # tamamlanmış adımı yeniden çalıştır
nohup ./dut_genom_analiz.sh -c config.sh > calisma.log 2>&1 &   # arka planda
```

## Adımlar
| Adım | İçerik | Araçlar |
|---|---|---|
| 01_qc | Ham okuma kalitesi | FastQC, MultiQC, seqkit |
| 02_trim | Adaptör/kalite kırpma | fastp |
| 03_kmer | Genom boyutu, heterozigotluk | Jellyfish, GenomeScope2 |
| 04_assembly | De novo montaj | hifiasm / Flye / SPAdes |
| 05_polish | Cilalama (ONT/Illumina montajı) | BWA-MEM2, Pilon |
| 06_purge | Haplotig temizleme | purge_dups |
| 07_eval | Montaj kalitesi | QUAST, BUSCO, Merqury |
| 08_repeat | Tekrar kütüphanesi + maskeleme | RepeatModeler2, RepeatMasker |
| 09_rnaseq | RNA-seq hizalama | HISAT2 |
| 10_annot | Gen tahmini | BRAKER3, gffread, BUSCO |
| 11_func | Fonksiyonel anotasyon, GO | eggNOG-mapper, InterProScan |
| 12_map | Yeniden dizileme hizalaması | BWA-MEM2, samtools |
| 13_variant | SNP/InDel çağırma ve filtre | bcftools |
| 14_vareff | Varyant etkisi | SnpEff |
| 15_popgen | PCA, ADMIXTURE, π, Tajima D, Fst, LD | PLINK, ADMIXTURE, vcftools, R |
| 16_phylo | SNP filogenisi | IQ-TREE2 |
| 17_compare | Ortologlar, genom hizalama | OrthoFinder, minimap2 |
| 18_report | Özet rapor | MultiQC |

## Senaryolar
- **Sadece yeniden dizileme verisi (birçok dut örneği, Illumina):** `ASSEMBLY_SAMPLE=""`,
  `REFERENCE=` hazır bir dut genomu (ör. *M. notabilis* / *M. alba*) ve
  `-s 01_qc,02_trim,12_map,13_variant,15_popgen,16_phylo,18_report`.
- **Yeni genom montajı + anotasyon:** HiFi (veya ONT) + RNA-seq örnekleri ile 01–11 adımları.
- **Hazır montajlı genomları karşılaştırma:** `COMPARE_GENOMES_DIR` / `COMPARE_PROTEOMES_DIR` ile 17_compare.

## Çıktılar
`sonuclar/` altında her adımın kendi klasörü, `logs/` altında kayıtlar ve
`18_report/OZET_RAPOR.txt` içinde tüm sonuçların özeti bulunur.
