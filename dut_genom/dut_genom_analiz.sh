#!/usr/bin/env bash
# =============================================================================
#  DUT (Morus spp.) GENOM ANALİZ BORU HATTI  —  A'dan Z'ye
# =============================================================================
#  Adımlar (her biri ayrı çalıştırılabilir, tamamlananlar atlanır):
#
#   01_qc          : Ham okuma kalite kontrolü (FastQC + MultiQC)
#   02_trim        : Adaptör/kalite kırpma (fastp)
#   03_kmer        : k-mer analizi, genom boyutu & heterozigotluk (Jellyfish + GenomeScope2)
#   04_assembly    : De novo montaj (HiFi: hifiasm | ONT: Flye | Illumina: SPAdes)
#   05_polish      : Montaj cilalama (Illumina okumalarıyla Pilon, ONT/SPAdes için)
#   06_purge       : Haplotip duplikasyonlarının temizlenmesi (purge_dups, opsiyonel)
#   07_eval        : Montaj değerlendirme (QUAST + BUSCO + Merqury)
#   08_repeat      : Tekrar dizi tespiti ve maskeleme (RepeatModeler2 + RepeatMasker)
#   09_rnaseq      : RNA-seq okumalarının genoma hizalanması (HISAT2) — gen tahmini için
#   10_annot       : Gen tahmini (BRAKER3) + BUSCO (protein modu)
#   11_func        : Fonksiyonel anotasyon (eggNOG-mapper, ops. InterProScan)
#   12_map         : Yeniden dizileme örneklerinin referansa hizalanması (BWA-MEM2)
#   13_variant     : Varyant çağırma ve filtreleme (bcftools)
#   14_vareff      : Varyant etki anotasyonu (SnpEff, opsiyonel)
#   15_popgen      : Popülasyon genetiği (PCA, ADMIXTURE, π / Fst, LD)
#   16_phylo       : SNP filogenisi (IQ-TREE2)
#   17_compare     : Karşılaştırmalı genomik (OrthoFinder + minimap2 sinteni)
#   18_report      : Özet rapor (MultiQC + özet tablo)
#
#  Kullanım:
#     ./dut_genom_analiz.sh -c config.sh                 # tüm adımlar
#     ./dut_genom_analiz.sh -c config.sh -s 01_qc,02_trim
#     ./dut_genom_analiz.sh -c config.sh -f 07_eval      # 07'den itibaren
#     ./dut_genom_analiz.sh -l                            # adımları listele
#     ./dut_genom_analiz.sh -c config.sh -k               # sadece araç kontrolü
# =============================================================================

# shellcheck disable=SC2064
set -Eeuo pipefail
shopt -s nullglob

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ----------------------------------------------------------------------------
# VARSAYILAN AYARLAR  (config.sh ile ezilebilir)
# ----------------------------------------------------------------------------
PROJECT="dut_genom"
OUTDIR="$PWD/sonuclar"
SAMPLES="$PWD/samples.tsv"         # örnek tablosu (bkz. samples.tsv.ornek)
THREADS=$(nproc 2>/dev/null || echo 8)
MEMORY_GB=64

# Montaj
ASSEMBLY_SAMPLE=""                 # montajı yapılacak örnek (samples.tsv içindeki ID)
REFERENCE=""                       # Hazır referans varsa (ör. Morus notabilis / M. alba) montaj atlanır
EXPECTED_GENOME_SIZE="350m"        # dut ~330-360 Mb (M. notabilis); poliploidlerde farklı olabilir
PLOIDY=2
RUN_PURGE_DUPS="yes"

# K-mer
KMER=21

# BUSCO
BUSCO_LINEAGES="embryophyta_odb10 eudicots_odb10"
BUSCO_DOWNLOAD_PATH=""             # boşsa BUSCO otomatik indirir

# Anotasyon
PROTEIN_DB=""                      # BRAKER için protein FASTA (ör. OrthoDB Viridiplantae)
SPECIES_NAME="Morus_sp"
EGGNOG_DATA_DIR=""                 # eggNOG-mapper veritabanı klasörü
RUN_INTERPROSCAN="no"

# Varyant filtreleri
MIN_QUAL=30
MIN_DP=5
MAX_DP=200
MIN_MQ=30
MAF=0.05
MAX_MISSING=0.2                    # en fazla %20 eksik genotip
ADMIXTURE_K_MIN=2
ADMIXTURE_K_MAX=8
POP_FILE=""                        # opsiyonel: "örnek<TAB>popülasyon" (Fst için)

# SnpEff
SNPEFF_DB=""                       # boşsa ve anotasyon varsa özel veritabanı kurulur

# Karşılaştırmalı genomik
COMPARE_GENOMES_DIR=""             # diğer dut/akraba genom FASTA'ları (*.fa)
COMPARE_PROTEOMES_DIR=""           # diğer türlerin protein FASTA'ları (*.fa / *.faa)

# ----------------------------------------------------------------------------
ALL_STEPS=(01_qc 02_trim 03_kmer 04_assembly 05_polish 06_purge 07_eval
           08_repeat 09_rnaseq 10_annot 11_func 12_map 13_variant 14_vareff
           15_popgen 16_phylo 17_compare 18_report)

# ----------------------------------------------------------------------------
# YARDIMCI FONKSİYONLAR
# ----------------------------------------------------------------------------
c_red=$'\e[31m'; c_grn=$'\e[32m'; c_ylw=$'\e[33m'; c_blu=$'\e[34m'; c_rst=$'\e[0m'
ts()   { date '+%Y-%m-%d %H:%M:%S'; }
log()  { echo "${c_blu}[$(ts)]${c_rst} $*" | tee -a "${LOGFILE:-/dev/null}" >&2; }
ok()   { echo "${c_grn}[$(ts)] ✔ $*${c_rst}" | tee -a "${LOGFILE:-/dev/null}" >&2; }
warn() { echo "${c_ylw}[$(ts)] ⚠ $*${c_rst}" | tee -a "${LOGFILE:-/dev/null}" >&2; }
die()  { echo "${c_red}[$(ts)] ✘ HATA: $*${c_rst}" | tee -a "${LOGFILE:-/dev/null}" >&2; exit 1; }

ERR_TRAP='die "Satır $LINENO: \"$BASH_COMMAND\" komutu başarısız oldu (çıkış kodu $?)."'
trap "$ERR_TRAP" ERR

have()      { command -v "$1" &>/dev/null; }
need()      { for t in "$@"; do have "$t" || die "'$t' bulunamadı. Kurulum için: conda env create -f environment.yml"; done; }
is_done()   { [[ -f "$OUTDIR/.checkpoints/$1.done" ]]; }
mark_done() { mkdir -p "$OUTDIR/.checkpoints"; date > "$OUTDIR/.checkpoints/$1.done"; }
yes_()      { [[ "${1,,}" =~ ^(yes|y|evet|e|true|1)$ ]]; }

usage() { sed -n '2,32p' "$0" | sed 's/^# \{0,1\}//'; exit 0; }

# samples.tsv okuma: sample_id  type  read1  read2
#   type: illumina | hifi | ont | rnaseq
samples_of() {   # $1 = tip
    awk -v t="$1" 'BEGIN{FS="\t"} !/^#/ && NF>=3 && $2==t {print $1}' "$SAMPLES"
}
read_field() {   # $1 = sample, $2 = alan numarası (3=R1, 4=R2)
    awk -v s="$1" -v f="$2" 'BEGIN{FS="\t"} !/^#/ && $1==s {print $f; exit}' "$SAMPLES"
}
sample_type() { read_field "$1" 2; }

# Kırpılmış okumaların yolu (kırpma yapılmadıysa ham okuma)
trimmed_r1() {
    local s=$1 f="$OUTDIR/02_trim/${1}_R1.trim.fq.gz"
    [[ -f "$f" ]] && echo "$f" || read_field "$s" 3
}
trimmed_r2() {
    local s=$1 f="$OUTDIR/02_trim/${1}_R2.trim.fq.gz" r2
    if [[ -f "$f" ]]; then echo "$f"; else r2=$(read_field "$s" 4); [[ "$r2" == "-" ]] && echo "" || echo "$r2"; fi
}

# Aktif genom (montaj → cilalı → purge → maskeli sırasıyla en günceli)
current_assembly() {
    local c
    for c in "$OUTDIR/06_purge/${PROJECT}.purged.fa" \
             "$OUTDIR/05_polish/${PROJECT}.polished.fa" \
             "$OUTDIR/04_assembly/${PROJECT}.asm.fa"; do
        [[ -s "$c" ]] && { echo "$c"; return; }
    done
    [[ -n "$REFERENCE" && -s "$REFERENCE" ]] && { echo "$REFERENCE"; return; }
    die "Kullanılabilir genom bulunamadı. Önce 04_assembly çalıştırın veya REFERENCE belirtin."
}
genome_ref() {   # hizalama/varyant için referans (maskesiz son montaj)
    local g; g=$(current_assembly)
    mkdir -p "$OUTDIR/ref"
    local r="$OUTDIR/ref/${PROJECT}.ref.fa"
    if [[ ! -s "$r" || "$g" -nt "$r" ]]; then
        # kontig adlarını sadeleştir (ilk boşluğa kadar)
        awk '/^>/{print $1; next}{print}' "$g" > "$r"
        samtools faidx "$r"
    fi
    echo "$r"
}

# ----------------------------------------------------------------------------
# 0) ARAÇ KONTROLÜ
# ----------------------------------------------------------------------------
check_tools() {
    log "Araç kontrolü yapılıyor..."
    local tools=(fastqc multiqc fastp jellyfish genomescope2 hifiasm flye spades.py
                 minimap2 bwa-mem2 samtools bcftools pilon purge_dups quast.py busco
                 merqury.sh meryl RepeatModeler RepeatMasker hisat2 braker.pl
                 emapper.py interproscan.sh snpEff vcftools plink admixture
                 iqtree2 orthofinder seqkit tabix bgzip gffread)
    local t missing=0
    for t in "${tools[@]}"; do
        if have "$t"; then printf "  %-18s %s\n" "$t" "${c_grn}VAR${c_rst}"
        else printf "  %-18s %s\n" "$t" "${c_ylw}YOK${c_rst}"; missing=$((missing+1)); fi
    done
    [[ $missing -gt 0 ]] && warn "$missing araç eksik. İlgili adımlar çalıştırıldığında hata verir." \
                         || ok "Tüm araçlar mevcut."
}

# ----------------------------------------------------------------------------
# 01) KALİTE KONTROL
# ----------------------------------------------------------------------------
step_01_qc() {
    need fastqc multiqc
    local d="$OUTDIR/01_qc"; mkdir -p "$d"
    local files=() s r1 r2
    while IFS=$'\t' read -r s _ r1 r2 _; do
        [[ -z "$s" || "$s" == \#* ]] && continue
        [[ -f "$r1" ]] && files+=("$r1") || warn "$s: $r1 bulunamadı"
        [[ -n "${r2:-}" && "$r2" != "-" && -f "$r2" ]] && files+=("$r2")
    done < "$SAMPLES"
    [[ ${#files[@]} -eq 0 ]] && die "samples.tsv içinde okunabilir dosya yok."
    fastqc -t "$THREADS" -o "$d" "${files[@]}"
    # Uzun okumalar için ek istatistik
    have seqkit && seqkit stats -a -T -j "$THREADS" "${files[@]}" > "$d/okuma_istatistikleri.tsv"
    multiqc -f -o "$d/multiqc" "$d"
}

# ----------------------------------------------------------------------------
# 02) KIRPMA (sadece kısa okumalar: illumina + rnaseq)
# ----------------------------------------------------------------------------
step_02_trim() {
    need fastp
    local d="$OUTDIR/02_trim"; mkdir -p "$d"
    local s r1 r2
    for s in $(samples_of illumina) $(samples_of rnaseq); do
        r1=$(read_field "$s" 3); r2=$(read_field "$s" 4)
        log "fastp: $s"
        if [[ -n "$r2" && "$r2" != "-" ]]; then
            fastp -i "$r1" -I "$r2" -o "$d/${s}_R1.trim.fq.gz" -O "$d/${s}_R2.trim.fq.gz" \
                  --detect_adapter_for_pe --cut_front --cut_tail -q 20 -l 50 \
                  -w "$(( THREADS > 16 ? 16 : THREADS ))" \
                  -j "$d/${s}.fastp.json" -h "$d/${s}.fastp.html" 2>> "$d/${s}.fastp.log"
        else
            fastp -i "$r1" -o "$d/${s}_R1.trim.fq.gz" --cut_front --cut_tail -q 20 -l 50 \
                  -w "$(( THREADS > 16 ? 16 : THREADS ))" \
                  -j "$d/${s}.fastp.json" -h "$d/${s}.fastp.html" 2>> "$d/${s}.fastp.log"
        fi
    done
}

# ----------------------------------------------------------------------------
# 03) K-MER ANALİZİ (genom boyutu, heterozigotluk, tekrar oranı)
# ----------------------------------------------------------------------------
step_03_kmer() {
    need jellyfish genomescope2
    local d="$OUTDIR/03_kmer"; mkdir -p "$d"
    local s="$ASSEMBLY_SAMPLE" reads=()
    # Tercih: Illumina okumaları (daha düşük hata), yoksa HiFi
    local ill; ill=$(samples_of illumina | head -n1)
    if [[ -n "$ill" ]]; then
        reads=("$(trimmed_r1 "$ill")"); local r2; r2=$(trimmed_r2 "$ill"); [[ -n "$r2" ]] && reads+=("$r2")
    elif [[ -n "$s" && "$(sample_type "$s")" == "hifi" ]]; then
        reads=("$(read_field "$s" 3)")
    else
        warn "k-mer analizi için Illumina veya HiFi okuması yok, adım atlanıyor."; return 0
    fi
    log "Jellyfish (k=$KMER) — okumalar: ${reads[*]}"
    jellyfish count -C -m "$KMER" -s 1G -t "$THREADS" -o "$d/reads.jf" \
        <(for f in "${reads[@]}"; do zcat -f "$f"; done)
    jellyfish histo -t "$THREADS" "$d/reads.jf" > "$d/reads.histo"
    rm -f "$d/reads.jf"
    genomescope2 -i "$d/reads.histo" -o "$d/genomescope" -k "$KMER" -p "$PLOIDY" -n "$PROJECT"
    grep -E "Homozygous|Heterozygous|Genome Haploid Length|Genome Repeat|Model Fit" \
        "$d/genomescope/${PROJECT}_summary.txt" | tee "$d/ozet.txt" || true
}

# ----------------------------------------------------------------------------
# 04) DE NOVO MONTAJ
# ----------------------------------------------------------------------------
step_04_assembly() {
    local d="$OUTDIR/04_assembly"; mkdir -p "$d"
    if [[ -z "$ASSEMBLY_SAMPLE" ]]; then
        [[ -n "$REFERENCE" ]] || die "ASSEMBLY_SAMPLE veya REFERENCE belirtilmeli."
        warn "ASSEMBLY_SAMPLE boş; hazır referans kullanılacak: $REFERENCE"; return 0
    fi
    local s="$ASSEMBLY_SAMPLE" t r1 r2
    t=$(sample_type "$s"); [[ -n "$t" ]] || die "$s samples.tsv içinde yok."
    r1=$(read_field "$s" 3)
    local out="$d/${PROJECT}.asm.fa"
    case "$t" in
      hifi)
        need hifiasm
        log "hifiasm ile HiFi montajı: $s"
        # Hi-C verisi varsa: --h1 / --h2 eklenerek faz ayrımlı montaj yapılabilir
        hifiasm -o "$d/$PROJECT" -t "$THREADS" "$r1" 2> "$d/hifiasm.log"
        awk '/^S/{print ">"$2"\n"$3}' "$d/${PROJECT}.bp.p_ctg.gfa" > "$out"
        [[ -f "$d/${PROJECT}.bp.hap1.p_ctg.gfa" ]] && \
            awk '/^S/{print ">"$2"\n"$3}' "$d/${PROJECT}.bp.hap1.p_ctg.gfa" > "$d/${PROJECT}.hap1.fa"
        [[ -f "$d/${PROJECT}.bp.hap2.p_ctg.gfa" ]] && \
            awk '/^S/{print ">"$2"\n"$3}' "$d/${PROJECT}.bp.hap2.p_ctg.gfa" > "$d/${PROJECT}.hap2.fa"
        ;;
      ont)
        need flye
        log "Flye ile ONT montajı: $s"
        flye --nano-hq "$r1" --genome-size "$EXPECTED_GENOME_SIZE" \
             --out-dir "$d/flye" --threads "$THREADS"
        cp "$d/flye/assembly.fasta" "$out"
        ;;
      illumina)
        need spades.py
        warn "Sadece kısa okumayla montaj parçalı olur; mümkünse HiFi/ONT kullanın."
        r1=$(trimmed_r1 "$s"); r2=$(trimmed_r2 "$s")
        if [[ -n "$r2" ]]; then
            spades.py -1 "$r1" -2 "$r2" -o "$d/spades" -t "$THREADS" -m "$MEMORY_GB" --isolate
        else
            spades.py -s "$r1" -o "$d/spades" -t "$THREADS" -m "$MEMORY_GB" --isolate
        fi
        cp "$d/spades/scaffolds.fasta" "$out"
        ;;
      *) die "Montaj için desteklenmeyen okuma tipi: $t" ;;
    esac
    have seqkit && seqkit stats -a -T "$out" > "$d/montaj_istatistik.tsv"
    ok "Montaj: $out"
}

# ----------------------------------------------------------------------------
# 05) CİLALAMA (Illumina okumaları ile Pilon; HiFi montajlar genelde gerekmez)
# ----------------------------------------------------------------------------
step_05_polish() {
    local d="$OUTDIR/05_polish"; mkdir -p "$d"
    local asm="$OUTDIR/04_assembly/${PROJECT}.asm.fa"
    [[ -s "$asm" ]] || { warn "Montaj yok (hazır referans?), cilalama atlandı."; return 0; }
    [[ "$(sample_type "$ASSEMBLY_SAMPLE")" == "hifi" ]] && { warn "HiFi montajı: cilalama atlandı."; return 0; }
    local ill; ill=$(samples_of illumina | head -n1)
    [[ -n "$ill" ]] || { warn "Cilalama için Illumina örneği yok, atlandı."; return 0; }
    need bwa-mem2 samtools pilon
    local cur="$asm" r1 r2 i
    r1=$(trimmed_r1 "$ill"); r2=$(trimmed_r2 "$ill")
    for i in 1 2; do
        log "Pilon turu $i"
        bwa-mem2 index "$cur"
        bwa-mem2 mem -t "$THREADS" "$cur" "$r1" ${r2:+"$r2"} \
          | samtools sort -@ "$THREADS" -o "$d/round$i.bam"
        samtools index "$d/round$i.bam"
        pilon -Xmx"${MEMORY_GB}"g --genome "$cur" --frags "$d/round$i.bam" \
              --output "round$i" --outdir "$d" --changes --threads "$THREADS"
        cur="$d/round$i.fasta"
    done
    cp "$cur" "$d/${PROJECT}.polished.fa"
}

# ----------------------------------------------------------------------------
# 06) PURGE_DUPS (heterozigot dut genomlarında haplotig fazlalığı giderir)
# ----------------------------------------------------------------------------
step_06_purge() {
    yes_ "$RUN_PURGE_DUPS" || { warn "RUN_PURGE_DUPS=no, atlandı."; return 0; }
    [[ -n "$ASSEMBLY_SAMPLE" ]] || { warn "Montaj yapılmadı, purge atlandı."; return 0; }
    need minimap2 purge_dups pbcstat calcuts split_fa get_seqs
    local d="$OUTDIR/06_purge"; mkdir -p "$d"
    local asm; asm=$(current_assembly)
    local t; t=$(sample_type "$ASSEMBLY_SAMPLE")
    local reads; reads=$(read_field "$ASSEMBLY_SAMPLE" 3)
    local preset="map-hifi"; [[ "$t" == "ont" ]] && preset="map-ont"
    [[ "$t" == "illumina" ]] && { warn "purge_dups uzun okuma ister, atlandı."; return 0; }
    (
      cd "$d"
      minimap2 -x "$preset" -t "$THREADS" "$asm" "$reads" | gzip -c > reads.paf.gz
      pbcstat reads.paf.gz
      calcuts PB.stat > cutoffs 2> calcuts.log
      split_fa "$asm" > asm.split
      minimap2 -x asm5 -DP -t "$THREADS" asm.split asm.split | gzip -c > asm.split.self.paf.gz
      purge_dups -2 -T cutoffs -c PB.base.cov asm.split.self.paf.gz > dups.bed 2> purge_dups.log
      get_seqs -e dups.bed "$asm"
      mv purged.fa "${PROJECT}.purged.fa"
    )
}

# ----------------------------------------------------------------------------
# 07) MONTAJ DEĞERLENDİRME
# ----------------------------------------------------------------------------
run_busco() {   # $1 girdi, $2 mod (genome|proteins), $3 çıktı klasörü
    local in=$1 mode=$2 out=$3 lin
    mkdir -p "$out"
    for lin in $BUSCO_LINEAGES; do
        log "BUSCO ($mode, $lin)"
        ( cd "$out" && busco -i "$in" -m "$mode" -l "$lin" -o "busco_${lin}" -c "$THREADS" -f \
            ${BUSCO_DOWNLOAD_PATH:+--download_path "$BUSCO_DOWNLOAD_PATH"} )
        cp "$out"/busco_"${lin}"/short_summary*.txt "$out/" 2>/dev/null || true
    done
}

step_07_eval() {
    need quast.py busco
    local d="$OUTDIR/07_eval"; mkdir -p "$d"
    local asm; asm=$(current_assembly)
    local list=("$asm") labels=("son_montaj")
    [[ -s "$OUTDIR/04_assembly/${PROJECT}.asm.fa" && "$asm" != "$OUTDIR/04_assembly/${PROJECT}.asm.fa" ]] && {
        list+=("$OUTDIR/04_assembly/${PROJECT}.asm.fa"); labels+=("ham_montaj"); }
    quast.py -t "$THREADS" -o "$d/quast" --large --eukaryote \
        -l "$(IFS=,; echo "${labels[*]}")" "${list[@]}"
    run_busco "$asm" genome "$d/busco"
    # Merqury: k-mer tabanlı doğruluk (QV) ve bütünlük
    if have meryl && have merqury.sh; then
        local ill reads=()
        ill=$(samples_of illumina | head -n1)
        if [[ -n "$ill" ]]; then reads=("$(trimmed_r1 "$ill")"); local r2; r2=$(trimmed_r2 "$ill"); [[ -n "$r2" ]] && reads+=("$r2")
        elif [[ -n "$ASSEMBLY_SAMPLE" && "$(sample_type "$ASSEMBLY_SAMPLE")" == "hifi" ]]; then reads=("$(read_field "$ASSEMBLY_SAMPLE" 3)"); fi
        if [[ ${#reads[@]} -gt 0 ]]; then
            mkdir -p "$d/merqury"
            ( cd "$d/merqury"
              meryl count k=$KMER threads="$THREADS" "${reads[@]}" output reads.meryl
              merqury.sh reads.meryl "$asm" "$PROJECT" > merqury.log 2>&1 ) || warn "Merqury başarısız oldu."
        fi
    else
        warn "Merqury/meryl yok, QV hesabı atlandı."
    fi
}

# ----------------------------------------------------------------------------
# 08) TEKRAR DİZİLERİ (de novo kütüphane + yumuşak maskeleme)
# ----------------------------------------------------------------------------
step_08_repeat() {
    need BuildDatabase RepeatModeler RepeatMasker
    local d="$OUTDIR/08_repeat"; mkdir -p "$d"
    local ref; ref=$(genome_ref)
    (
      cd "$d"
      BuildDatabase -name "$PROJECT" "$ref" > builddb.log 2>&1
      RepeatModeler -database "$PROJECT" -threads "$THREADS" -LTRStruct > repeatmodeler.log 2>&1
      RepeatMasker -pa "$(( THREADS/4 > 0 ? THREADS/4 : 1 ))" -lib "${PROJECT}-families.fa" \
                   -xsmall -gff -html -dir . "$ref" > repeatmasker.log 2>&1
      cp "$(basename "$ref").masked" "${PROJECT}.softmasked.fa"
    )
    ok "Yumuşak maskeli genom: $d/${PROJECT}.softmasked.fa  (özet: $d/*.tbl)"
}

# ----------------------------------------------------------------------------
# 09) RNA-SEQ HİZALAMA (gen tahmini kanıtı)
# ----------------------------------------------------------------------------
step_09_rnaseq() {
    local rs; rs=$(samples_of rnaseq)
    [[ -n "$rs" ]] || { warn "RNA-seq örneği yok, atlandı (BRAKER sadece proteinle çalışır)."; return 0; }
    need hisat2 hisat2-build samtools
    local d="$OUTDIR/09_rnaseq"; mkdir -p "$d"
    local ref s r1 r2; ref=$(genome_ref)
    [[ -f "$d/idx.1.ht2" ]] || hisat2-build -p "$THREADS" "$ref" "$d/idx" > "$d/build.log" 2>&1
    for s in $rs; do
        r1=$(trimmed_r1 "$s"); r2=$(trimmed_r2 "$s")
        log "HISAT2: $s"
        if [[ -n "$r2" ]]; then
            hisat2 -p "$THREADS" --dta -x "$d/idx" -1 "$r1" -2 "$r2" 2> "$d/$s.hisat2.log"
        else
            hisat2 -p "$THREADS" --dta -x "$d/idx" -U "$r1" 2> "$d/$s.hisat2.log"
        fi | samtools sort -@ "$THREADS" -o "$d/$s.bam"
        samtools index "$d/$s.bam"
    done
}

# ----------------------------------------------------------------------------
# 10) GEN TAHMİNİ (BRAKER3)
# ----------------------------------------------------------------------------
step_10_annot() {
    need braker.pl gffread
    local d="$OUTDIR/10_annot"; mkdir -p "$d"
    local masked="$OUTDIR/08_repeat/${PROJECT}.softmasked.fa"
    [[ -s "$masked" ]] || die "Maskeli genom yok, önce 08_repeat çalıştırın."
    local args=(--genome="$masked" --species="${SPECIES_NAME}_$(date +%s)" --threads="$THREADS"
                --workingdir="$d/braker" --gff3)
    local bams=("$OUTDIR"/09_rnaseq/*.bam)
    [[ ${#bams[@]} -gt 0 ]] && args+=(--bam="$(IFS=,; echo "${bams[*]}")")
    [[ -n "$PROTEIN_DB" ]] && args+=(--prot_seq="$PROTEIN_DB")
    [[ ${#bams[@]} -eq 0 && -z "$PROTEIN_DB" ]] && die "BRAKER için RNA-seq BAM veya PROTEIN_DB gerekli."
    braker.pl "${args[@]}" > "$d/braker.log" 2>&1
    cp "$d/braker/braker.gff3" "$d/${PROJECT}.genes.gff3"
    gffread "$d/${PROJECT}.genes.gff3" -g "$(genome_ref)" \
        -x "$d/${PROJECT}.cds.fa" -y "$d/${PROJECT}.proteins.fa"
    # En uzun izoform protein seti (OrthoFinder/BUSCO için)
    have seqkit && seqkit fx2tab -n -l "$d/${PROJECT}.proteins.fa" | \
        awk 'BEGIN{FS="\t"}{split($1,a," "); id=a[1]; g=id; sub(/\.t[0-9]+$/,"",g);
             if($2>L[g]){L[g]=$2; B[g]=id}} END{for(g in B) print B[g]}' > "$d/longest.ids" && \
        seqkit grep -f "$d/longest.ids" "$d/${PROJECT}.proteins.fa" > "$d/${PROJECT}.proteins.longest.fa"
    local n; n=$(grep -c $'\tgene\t' "$d/${PROJECT}.genes.gff3" || true)
    ok "Tahmin edilen gen sayısı: $n"
    run_busco "$d/${PROJECT}.proteins.fa" proteins "$d/busco"
}

# ----------------------------------------------------------------------------
# 11) FONKSİYONEL ANOTASYON
# ----------------------------------------------------------------------------
step_11_func() {
    need emapper.py
    local d="$OUTDIR/11_func"; mkdir -p "$d"
    local prot="$OUTDIR/10_annot/${PROJECT}.proteins.fa"
    [[ -s "$prot" ]] || die "Protein dosyası yok, önce 10_annot çalıştırın."
    emapper.py -i "$prot" -o "$PROJECT" --output_dir "$d" --cpu "$THREADS" \
        --itype proteins --tax_scope Viridiplantae --go_evidence non-electronic \
        ${EGGNOG_DATA_DIR:+--data_dir "$EGGNOG_DATA_DIR"} --override
    if yes_ "$RUN_INTERPROSCAN" && have interproscan.sh; then
        sed 's/\*$//' "$prot" > "$d/prot.nostop.fa"
        interproscan.sh -i "$d/prot.nostop.fa" -f tsv,gff3 -goterms -pa -cpu "$THREADS" \
            -d "$d/interproscan"
    fi
    # GO terimleri tablosu (zenginleştirme analizleri için)
    awk 'BEGIN{FS="\t"} !/^#/ && $10!="-" && $10!="" {print $1"\t"$10}' \
        "$d/${PROJECT}.emapper.annotations" > "$d/gen2GO.tsv" || true
}

# ----------------------------------------------------------------------------
# 12) YENİDEN DİZİLEME HİZALAMASI (Illumina örnekleri → referans)
# ----------------------------------------------------------------------------
step_12_map() {
    need bwa-mem2 samtools
    local d="$OUTDIR/12_map"; mkdir -p "$d"
    local ref; ref=$(genome_ref)
    [[ -f "$ref.bwt.2bit.64" ]] || bwa-mem2 index "$ref"
    local s r1 r2
    for s in $(samples_of illumina); do
        [[ -s "$d/$s.dedup.bam" ]] && { log "$s zaten hizalanmış."; continue; }
        r1=$(trimmed_r1 "$s"); r2=$(trimmed_r2 "$s")
        log "BWA-MEM2: $s"
        bwa-mem2 mem -t "$THREADS" -R "@RG\tID:$s\tSM:$s\tPL:ILLUMINA\tLB:$s" "$ref" "$r1" ${r2:+"$r2"} \
          | samtools fixmate -@ "$THREADS" -m - - \
          | samtools sort -@ "$THREADS" -m 2G -o "$d/$s.sorted.bam"
        samtools markdup -@ "$THREADS" -r -s "$d/$s.sorted.bam" "$d/$s.dedup.bam" 2> "$d/$s.markdup.log"
        samtools index "$d/$s.dedup.bam"
        rm -f "$d/$s.sorted.bam"
        samtools flagstat -@ "$THREADS" "$d/$s.dedup.bam" > "$d/$s.flagstat.txt"
        samtools coverage "$d/$s.dedup.bam" > "$d/$s.coverage.txt"
    done
}

# ----------------------------------------------------------------------------
# 13) VARYANT ÇAĞIRMA ve FİLTRELEME
# ----------------------------------------------------------------------------
step_13_variant() {
    need bcftools tabix
    local d="$OUTDIR/13_variant"; mkdir -p "$d"
    local ref; ref=$(genome_ref)
    local bams=("$OUTDIR"/12_map/*.dedup.bam)
    [[ ${#bams[@]} -gt 0 ]] || die "BAM dosyası yok, önce 12_map çalıştırın."
    printf '%s\n' "${bams[@]}" > "$d/bam.list"

    # Kontig bazında paralel çağırma
    log "bcftools mpileup/call (${#bams[@]} örnek)"
    mkdir -p "$d/parts"
    cut -f1 "$ref.fai" | xargs -P "$THREADS" -I{} sh -c '
        bcftools mpileup -Ou -f "$1" -b "$2" -r "$3" -q 20 -Q 20 -a AD,DP,SP 2>/dev/null |
        bcftools call -mv -Oz -o "$4/parts/$3.vcf.gz" 2>/dev/null' _ "$ref" "$d/bam.list" {} "$d"
    ls "$d"/parts/*.vcf.gz | sort -V > "$d/parts.list"
    bcftools concat -f "$d/parts.list" -Oz -o "$d/${PROJECT}.raw.vcf.gz" --threads "$THREADS"
    tabix -f -p vcf "$d/${PROJECT}.raw.vcf.gz"
    rm -rf "$d/parts"

    log "Filtreleme: QUAL>=$MIN_QUAL, DP $MIN_DP-$MAX_DP, MQ>=$MIN_MQ, MAF>=$MAF, eksik<=$MAX_MISSING"
    bcftools norm -f "$ref" -m -any "$d/${PROJECT}.raw.vcf.gz" -Ou |
      bcftools filter -e "QUAL<$MIN_QUAL || MQ<$MIN_MQ" -Ou |
      bcftools filter -S . -e "FMT/DP<$MIN_DP || FMT/DP>$MAX_DP" -Ou |
      bcftools view -v snps -m2 -M2 -Ou |
      bcftools +fill-tags -Ou -- -t AF,MAF,F_MISSING |
      bcftools view -i "MAF>=$MAF && F_MISSING<=$MAX_MISSING" -Oz -o "$d/${PROJECT}.snps.filt.vcf.gz"
    tabix -f -p vcf "$d/${PROJECT}.snps.filt.vcf.gz"

    bcftools view -v indels "$d/${PROJECT}.raw.vcf.gz" -Ou |
      bcftools filter -e "QUAL<$MIN_QUAL || MQ<$MIN_MQ" -Oz -o "$d/${PROJECT}.indels.filt.vcf.gz"
    tabix -f -p vcf "$d/${PROJECT}.indels.filt.vcf.gz"

    bcftools stats -s - "$d/${PROJECT}.snps.filt.vcf.gz" > "$d/snps.stats.txt"
    # Örnek başına heterozigotluk
    bcftools stats -s - "$d/${PROJECT}.snps.filt.vcf.gz" | awk -F'\t' '$1=="PSC"{
        print $3"\thomRR="$4"\thomAA="$5"\thet="$6"\thet_orani="($6/($4+$5+$6+1e-9))}' > "$d/heterozigotluk.tsv"
    ok "SNP sayısı: $(bcftools view -H "$d/${PROJECT}.snps.filt.vcf.gz" | wc -l)"
}

# ----------------------------------------------------------------------------
# 14) VARYANT ETKİ ANALİZİ (SnpEff)
# ----------------------------------------------------------------------------
step_14_vareff() {
    have snpEff || { warn "snpEff yok, atlandı."; return 0; }
    local d="$OUTDIR/14_vareff"; mkdir -p "$d"
    local vcf="$OUTDIR/13_variant/${PROJECT}.snps.filt.vcf.gz"
    local db="$SNPEFF_DB"
    if [[ -z "$db" ]]; then
        local gff="$OUTDIR/10_annot/${PROJECT}.genes.gff3"
        [[ -s "$gff" ]] || { warn "SnpEff için anotasyon yok, atlandı."; return 0; }
        db="$PROJECT"
        mkdir -p "$d/data/$db"
        cp "$(genome_ref)" "$d/data/$db/sequences.fa"
        cp "$gff" "$d/data/$db/genes.gff"
        cp "$OUTDIR/10_annot/${PROJECT}.cds.fa" "$d/data/$db/cds.fa"
        cp "$OUTDIR/10_annot/${PROJECT}.proteins.fa" "$d/data/$db/protein.fa"
        printf 'data.dir = %s/data/\n%s.genome : %s\n' "$d" "$db" "$db" > "$d/snpEff.config"
        snpEff build -c "$d/snpEff.config" -gff3 -v -noCheckCds -noCheckProtein "$db" > "$d/build.log" 2>&1
        snpEff ann -c "$d/snpEff.config" -stats "$d/snpeff.html" "$db" "$vcf" | bgzip > "$d/${PROJECT}.ann.vcf.gz"
    else
        snpEff ann -stats "$d/snpeff.html" "$db" "$vcf" | bgzip > "$d/${PROJECT}.ann.vcf.gz"
    fi
    tabix -f -p vcf "$d/${PROJECT}.ann.vcf.gz"
}

# ----------------------------------------------------------------------------
# 15) POPÜLASYON GENETİĞİ
# ----------------------------------------------------------------------------
step_15_popgen() {
    need plink bcftools
    local d="$OUTDIR/15_popgen"; mkdir -p "$d"
    local vcf="$OUTDIR/13_variant/${PROJECT}.snps.filt.vcf.gz"
    [[ -s "$vcf" ]] || die "Filtreli VCF yok, önce 13_variant çalıştırın."
    local n; n=$(bcftools query -l "$vcf" | wc -l)
    [[ $n -ge 3 ]] || { warn "Popülasyon analizi için en az 3 örnek gerekir ($n var)."; return 0; }

    # SNP kimliklerini ata ve PLINK formatına çevir
    bcftools annotate --set-id '%CHROM:%POS' "$vcf" -Oz -o "$d/ids.vcf.gz"
    plink --vcf "$d/ids.vcf.gz" --allow-extra-chr --double-id --set-missing-var-ids @:# \
          --make-bed --out "$d/all" > /dev/null
    # Bitki kontig adları için kromozom kodlarını sayısallaştır (ADMIXTURE gereği)
    awk '{ if(!($1 in m)) m[$1]=++c; $1=m[$1]; print }' OFS='\t' "$d/all.bim" > "$d/all.bim.tmp" && mv "$d/all.bim.tmp" "$d/all.bim"

    # LD budama
    plink --bfile "$d/all" --allow-extra-chr --indep-pairwise 50 10 0.2 --out "$d/ld" > /dev/null
    plink --bfile "$d/all" --allow-extra-chr --extract "$d/ld.prune.in" --make-bed --out "$d/pruned" > /dev/null

    # PCA
    plink --bfile "$d/pruned" --allow-extra-chr --pca "$(( n-1 < 10 ? n-1 : 10 ))" --out "$d/pca" > /dev/null
    ok "PCA: $d/pca.eigenvec"

    # Akrabalık / IBS mesafe matrisi
    plink --bfile "$d/pruned" --allow-extra-chr --distance square 1-ibs --out "$d/ibs" > /dev/null

    # ADMIXTURE
    if have admixture; then
        local k
        ( cd "$d"
          for k in $(seq "$ADMIXTURE_K_MIN" "$ADMIXTURE_K_MAX"); do
              [[ $k -ge $n ]] && break
              admixture --cv -j"$THREADS" pruned.bed "$k" > "admixture_K$k.log" 2>&1
          done
          grep -h "CV error" admixture_K*.log | sort -t: -k2 -g > admixture_CV.txt || true )
        log "En iyi K (en düşük CV): $(head -n1 "$d/admixture_CV.txt" 2>/dev/null)"
    fi

    # Nükleotit çeşitliliği, Tajima D, heterozigotluk (vcftools)
    if have vcftools; then
        vcftools --gzvcf "$vcf" --window-pi 100000 --out "$d/pi"         2> /dev/null
        vcftools --gzvcf "$vcf" --TajimaD 100000  --out "$d/tajima"     2> /dev/null
        vcftools --gzvcf "$vcf" --het             --out "$d/het"        2> /dev/null
        vcftools --gzvcf "$vcf" --geno-r2 --ld-window-bp 100000 --thin 1000 --out "$d/ld_decay" 2> /dev/null || true
        # Popülasyonlar arası Fst
        if [[ -n "$POP_FILE" && -s "$POP_FILE" ]]; then
            local pops p q
            pops=$(cut -f2 "$POP_FILE" | sort -u)
            for p in $pops; do awk -v p="$p" '$2==p{print $1}' "$POP_FILE" > "$d/pop_$p.txt"; done
            for p in $pops; do for q in $pops; do
                [[ "$p" < "$q" ]] || continue
                vcftools --gzvcf "$vcf" --weir-fst-pop "$d/pop_$p.txt" --weir-fst-pop "$d/pop_$q.txt" \
                         --fst-window-size 100000 --out "$d/fst_${p}_vs_${q}" 2> "$d/fst_${p}_vs_${q}.log"
                grep "weighted Fst" "$d/fst_${p}_vs_${q}.log" | sed "s/^/$p-$q: /" >> "$d/fst_ozet.txt"
            done; done
        fi
    fi

    # Grafikler (R varsa)
    if have Rscript; then
        Rscript "$SCRIPT_DIR/grafikler.R" "$d" "${POP_FILE:-NA}" || warn "R grafikleri oluşturulamadı."
    fi
}

# ----------------------------------------------------------------------------
# 16) SNP FİLOGENİSİ
# ----------------------------------------------------------------------------
step_16_phylo() {
    need iqtree2 bcftools
    local d="$OUTDIR/16_phylo"; mkdir -p "$d"
    local vcf="$OUTDIR/13_variant/${PROJECT}.snps.filt.vcf.gz"
    local pr="$OUTDIR/15_popgen/ld.prune.in"
    local src="$vcf"
    if [[ -s "$pr" ]]; then
        sed 's/:/\t/' "$pr" > "$d/pruned.pos"
        bcftools view -T "$d/pruned.pos" "$vcf" -Oz -o "$d/pruned.vcf.gz"; src="$d/pruned.vcf.gz"
    fi
    # VCF → PHYLIP (IUPAC heterozigot kodlarıyla)
    log "VCF → PHYLIP"
    bcftools query -l "$src" > "$d/samples.txt"
    bcftools query -f '%REF\t%ALT[\t%GT]\n' "$src" | awk -v OFS='' '
      BEGIN{ iu["AC"]="M";iu["CA"]="M";iu["AG"]="R";iu["GA"]="R";iu["AT"]="W";iu["TA"]="W";
             iu["CG"]="S";iu["GC"]="S";iu["CT"]="Y";iu["TC"]="Y";iu["GT"]="K";iu["TG"]="K" }
      { for(i=3;i<=NF;i++){ g=$i; gsub(/\|/,"/",g)
          if(g=="0/0") c=$1; else if(g=="1/1") c=$2;
          else if(g=="0/1"||g=="1/0") c=iu[$1$2]; else c="N";
          seq[i-2]=seq[i-2] c }
        ns=NF-2; L++ }
      END{ for(i=1;i<=ns;i++) print seq[i] > "/dev/stdout" }' > "$d/seqs.txt"
    local nsamp len; nsamp=$(wc -l < "$d/samples.txt"); len=$(head -n1 "$d/seqs.txt" | tr -d '\n' | wc -c)
    { echo "$nsamp $len"; paste -d' ' "$d/samples.txt" "$d/seqs.txt"; } > "$d/${PROJECT}.phy"
    [[ $nsamp -ge 4 ]] || { warn "Filogeni için en az 4 örnek gerekir."; return 0; }
    iqtree2 -s "$d/${PROJECT}.phy" -m MFP+ASC -B 1000 -T AUTO --threads-max "$THREADS" \
            --prefix "$d/${PROJECT}" -redo > "$d/iqtree.log" 2>&1 || {
        warn "+ASC başarısız (sabit sütun?), ASC olmadan tekrar deneniyor."
        iqtree2 -s "$d/${PROJECT}.phy" -m MFP -B 1000 -T AUTO --threads-max "$THREADS" \
                --prefix "$d/${PROJECT}" -redo > "$d/iqtree.log" 2>&1; }
    ok "Ağaç: $d/${PROJECT}.treefile"
}

# ----------------------------------------------------------------------------
# 17) KARŞILAŞTIRMALI GENOMİK
# ----------------------------------------------------------------------------
step_17_compare() {
    local d="$OUTDIR/17_compare"; mkdir -p "$d"
    # 17a) Ortolog grupları
    if [[ -n "$COMPARE_PROTEOMES_DIR" && -d "$COMPARE_PROTEOMES_DIR" ]] && have orthofinder; then
        mkdir -p "$d/proteomes"
        local own="$OUTDIR/10_annot/${PROJECT}.proteins.longest.fa"
        [[ -s "$own" ]] && cp "$own" "$d/proteomes/${PROJECT}.fa"
        cp "$COMPARE_PROTEOMES_DIR"/*.fa* "$d/proteomes/" 2>/dev/null || true
        rm -rf "$d/proteomes/OrthoFinder"
        orthofinder -f "$d/proteomes" -t "$THREADS" -a "$(( THREADS/4 > 0 ? THREADS/4 : 1 ))" > "$d/orthofinder.log" 2>&1
        ok "OrthoFinder sonuçları: $d/proteomes/OrthoFinder/"
    else
        warn "COMPARE_PROTEOMES_DIR yok veya OrthoFinder kurulu değil; ortolog analizi atlandı."
    fi
    # 17b) Genom-genom hizalama (sinteni / yapısal farklılık)
    if [[ -n "$COMPARE_GENOMES_DIR" && -d "$COMPARE_GENOMES_DIR" ]] && have minimap2; then
        local ref g name; ref=$(genome_ref)
        for g in "$COMPARE_GENOMES_DIR"/*.{fa,fasta,fna}{,.gz}; do
            name=$(basename "$g"); name=${name%%.*}
            log "minimap2 asm: $PROJECT vs $name"
            minimap2 -x asm10 -t "$THREADS" -c --cs "$ref" "$g" > "$d/${name}.paf"
            # Hizalanan toplam baz ve ortalama kimlik
            awk -v n="$name" '{al+=$11; m+=$10} END{printf "%s\thizalanan_bp=%d\tkimlik=%.4f\n", n, al, (al?m/al:0)}' \
                "$d/${name}.paf" >> "$d/hizalama_ozet.tsv"
            if have paftools.js; then
                sort -k6,6 -k8,8n "$d/${name}.paf" | paftools.js call -f "$ref" -L 10000 - \
                    > "$d/${name}.varyant.vcf" 2> "$d/${name}.paftools.log" || true
            fi
        done
    else
        warn "COMPARE_GENOMES_DIR yok; genom karşılaştırması atlandı."
    fi
}

# ----------------------------------------------------------------------------
# 18) RAPOR
# ----------------------------------------------------------------------------
step_18_report() {
    local d="$OUTDIR/18_report"; mkdir -p "$d"
    have multiqc && multiqc -f -o "$d/multiqc" "$OUTDIR" > /dev/null 2>&1 || true
    local r="$d/OZET_RAPOR.txt"
    {
      echo "=============================================="
      echo " DUT GENOM ANALİZİ ÖZET RAPORU — $PROJECT"
      echo " Tarih: $(ts)"
      echo "=============================================="
      echo; echo "## Tamamlanan adımlar"; ls "$OUTDIR/.checkpoints" 2>/dev/null | sed 's/.done//; s/^/  - /'
      echo; echo "## GenomeScope (k-mer)"; cat "$OUTDIR/03_kmer/ozet.txt" 2>/dev/null || echo "  yok"
      echo; echo "## Montaj istatistikleri (QUAST)"
      grep -E "^(# contigs |Total length |N50|L50|GC|Largest contig)" "$OUTDIR/07_eval/quast/report.txt" 2>/dev/null || echo "  yok"
      echo; echo "## BUSCO (genom)"; grep -h "C:" "$OUTDIR"/07_eval/busco/short_summary*.txt 2>/dev/null || echo "  yok"
      echo; echo "## Merqury QV"; cat "$OUTDIR/07_eval/merqury/${PROJECT}.qv" 2>/dev/null || echo "  yok"
      echo; echo "## Tekrar içeriği"; grep -E "bases masked|Retroelements|DNA transposons|LTR" "$OUTDIR"/08_repeat/*.tbl 2>/dev/null || echo "  yok"
      echo; echo "## Gen anotasyonu"
      [[ -s "$OUTDIR/10_annot/${PROJECT}.genes.gff3" ]] && \
          echo "  Gen sayısı: $(grep -c $'\tgene\t' "$OUTDIR/10_annot/${PROJECT}.genes.gff3")" || echo "  yok"
      grep -h "C:" "$OUTDIR"/10_annot/busco/short_summary*.txt 2>/dev/null | sed 's/^/  BUSCO protein: /'
      [[ -s "$OUTDIR/11_func/${PROJECT}.emapper.annotations" ]] && \
          echo "  eggNOG ile anotlanan: $(grep -vc '^#' "$OUTDIR/11_func/${PROJECT}.emapper.annotations")"
      echo; echo "## Varyantlar"
      grep -E "^SN" "$OUTDIR/13_variant/snps.stats.txt" 2>/dev/null | cut -f3- || echo "  yok"
      echo; echo "## Heterozigotluk (örnek başına)"; cat "$OUTDIR/13_variant/heterozigotluk.tsv" 2>/dev/null || echo "  yok"
      echo; echo "## ADMIXTURE CV"; cat "$OUTDIR/15_popgen/admixture_CV.txt" 2>/dev/null || echo "  yok"
      echo; echo "## Fst"; cat "$OUTDIR/15_popgen/fst_ozet.txt" 2>/dev/null || echo "  yok"
      echo; echo "## Filogeni"; ls "$OUTDIR/16_phylo/"*.treefile 2>/dev/null || echo "  yok"
      echo; echo "## Genom karşılaştırma"; cat "$OUTDIR/17_compare/hizalama_ozet.tsv" 2>/dev/null || echo "  yok"
    } > "$r"
    cat "$r"
    ok "Rapor: $r"
}

# ----------------------------------------------------------------------------
# ANA AKIŞ
# ----------------------------------------------------------------------------
main() {
    local config="" steps_arg="" from_arg="" only_check=0 force=0
    while getopts ":c:s:f:t:lkFh" opt; do
        case $opt in
          c) config=$OPTARG ;;
          s) steps_arg=$OPTARG ;;
          f) from_arg=$OPTARG ;;
          t) THREADS_ARG=$OPTARG ;;
          l) printf '%s\n' "${ALL_STEPS[@]}"; exit 0 ;;
          k) only_check=1 ;;
          F) force=1 ;;
          h) usage ;;
          *) usage ;;
        esac
    done
    if [[ -n "$config" ]]; then
        [[ -f "$config" ]] || die "Config bulunamadı: $config"
        # shellcheck disable=SC1090
        source "$config"
    fi
    [[ -n "${THREADS_ARG:-}" ]] && THREADS=$THREADS_ARG
    mkdir -p "$OUTDIR/logs"
    LOGFILE="$OUTDIR/logs/pipeline_$(date +%Y%m%d_%H%M%S).log"

    log "Proje: $PROJECT | Çıktı: $OUTDIR | CPU: $THREADS | RAM: ${MEMORY_GB}G"
    check_tools
    [[ $only_check -eq 1 ]] && exit 0
    [[ -f "$SAMPLES" ]] || die "Örnek tablosu bulunamadı: $SAMPLES (bkz. samples.tsv.ornek)"

    local steps=()
    if [[ -n "$steps_arg" ]]; then
        IFS=, read -ra steps <<< "$steps_arg"
    elif [[ -n "$from_arg" ]]; then
        local on=0 s
        for s in "${ALL_STEPS[@]}"; do [[ "$s" == "$from_arg" ]] && on=1; [[ $on -eq 1 ]] && steps+=("$s"); done
        [[ ${#steps[@]} -gt 0 ]] || die "Bilinmeyen adım: $from_arg"
    else
        steps=("${ALL_STEPS[@]}")
    fi

    local s start
    for s in "${steps[@]}"; do
        declare -F "step_$s" > /dev/null || die "Bilinmeyen adım: $s  (liste için -l)"
        if is_done "$s" && [[ $force -eq 0 ]]; then
            log "⏭  $s daha önce tamamlanmış, atlanıyor (tekrar için -F)."; continue
        fi
        log "▶  $s başlıyor"
        start=$(date +%s)
        trap - ERR; set +e
        ( set -Eeuo pipefail; trap "$ERR_TRAP" ERR; "step_$s" ) 2>&1 | tee -a "$OUTDIR/logs/$s.log"
        local rc=${PIPESTATUS[0]}
        set -e; trap "$ERR_TRAP" ERR
        [[ $rc -eq 0 ]] || die "$s başarısız oldu (kod $rc). Ayrıntı: $OUTDIR/logs/$s.log — düzeltip aynı komutla devam edebilirsiniz."
        mark_done "$s"
        ok "$s tamamlandı ($(( ($(date +%s)-start)/60 )) dk)"
    done
    ok "Boru hattı bitti. Sonuçlar: $OUTDIR"
}

main "$@"
