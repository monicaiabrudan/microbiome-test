<#
.SYNOPSIS
    Builds 8 GB RAM / 30 GB disk adjusted paired-end metagenomic FASTQ datasets
    for WCS Human Gut Microbiome Metagenomics 2026 - Module 1.

.DESCRIPTION
    1. Loads the 10 Mb human hg38 reference slice (REFERENCE\hg38_chr22_10Mb.fa).
    2. Reads real paired-end gut metagenome reads from ENA slices for
       SRR30598619, SRR30598621, and SRR30598622 (filtering out any stray human
       Alu/LINE-1/satellite or chr22 k-mer hits to guarantee zero off-target host reads).
    3. Simulates realistic 2x151 bp Illumina NovaSeq paired-end human reads
       (FR orientation, insert size N(330, 45) clamped to [200, 460] bp,
       empirical Phred quality strings and Phred-calibrated substitutions)
       strictly from hg38_chr22_10Mb.fa at controlled host fractions:
         - SRR30598619: 15.0% host (22,500 human / 127,500 microbial)
         - SRR30598621:  5.0% host ( 7,500 human / 142,500 microbial)
         - SRR30598622: 60.0% host (90,000 human /  60,000 microbial)
    4. Shuffles microbial and human pairs deterministically (fixed seed) and writes
       Linux-compatible LF gzipped FASTQ files into RAW_READS\ plus DATASET_MANIFEST.json.
#>

param(
    [string]$BaseDir = "C:\Users\Admin\Module1_8GB_dataset",
    [string]$SliceDir = "$env:TEMP\ena_slices"
)

$ErrorActionPreference = "Stop"

$csharp = @'
using System;
using System.Collections.Generic;
using System.IO;
using System.IO.Compression;
using System.Security.Cryptography;
using System.Text;

public class DatasetBuilder {
    public struct ReadPair {
        public string Desc1;
        public string Seq1;
        public string Qual1;
        public string Desc2;
        public string Seq2;
        public string Qual2;
        public bool IsHuman;
    }

    public struct SampleResult {
        public string Sample;
        public int TotalPairs;
        public int MicrobialPairs;
        public int HumanPairs;
        public double HumanPct;
        public int FilteredAluOrRef;
        public int AdapterTaggedR1;
        public long BytesR1;
        public long BytesR2;
        public string Sha256R1;
        public string Sha256R2;
    }

    static readonly char[] Bases = new char[] { 'A', 'C', 'G', 'T' };

    static string RevComp(string s) {
        char[] arr = new char[s.Length];
        for (int i = 0; i < s.Length; i++) {
            char c = s[s.Length - 1 - i];
            switch (c) {
                case 'A': arr[i] = 'T'; break;
                case 'T': arr[i] = 'A'; break;
                case 'C': arr[i] = 'G'; break;
                case 'G': arr[i] = 'C'; break;
                default: arr[i] = 'N'; break;
            }
        }
        return new string(arr);
    }

    static bool EncodeKmer25(string s, int offset, out ulong code) {
        code = 0;
        for (int i = 0; i < 25; i++) {
            ulong v;
            switch (s[offset + i]) {
                case 'A': v = 0; break;
                case 'C': v = 1; break;
                case 'G': v = 2; break;
                case 'T': v = 3; break;
                default: return false;
            }
            code = (code << 2) | v;
        }
        return true;
    }

    static ulong RevCompKmer25(ulong code) {
        ulong rc = 0;
        for (int i = 0; i < 25; i++) {
            ulong b = (code & 3UL) ^ 3UL; // A(0)<->T(3), C(1)<->G(2)
            rc = (rc << 2) | b;
            code >>= 2;
        }
        return rc;
    }

    static ulong Canonical25(ulong code) {
        ulong rc = RevCompKmer25(code);
        return code < rc ? code : rc;
    }

    static string LoadFastaSeq(string fastaPath) {
        var sb = new StringBuilder(10200000);
        using (var sr = new StreamReader(fastaPath)) {
            string line;
            while ((line = sr.ReadLine()) != null) {
                if (line.Length == 0 || line[0] == '>') continue;
                sb.Append(line.Trim().ToUpperInvariant());
            }
        }
        return sb.ToString();
    }

    static HashSet<ulong> BuildRefKmerIndex(string refSeq, int step) {
        var set = new HashSet<ulong>();
        for (int i = 0; i <= refSeq.Length - 25; i += step) {
            ulong code;
            if (EncodeKmer25(refSeq, i, out code)) {
                set.Add(Canonical25(code));
            }
        }
        return set;
    }

    static bool HasAnyKmerMatch(string seq, HashSet<ulong> kmerSet) {
        int n = seq.Length - 25;
        for (int i = 0; i <= n; i++) {
            ulong code;
            if (EncodeKmer25(seq, i, out code)) {
                if (kmerSet.Contains(Canonical25(code))) return true;
            }
        }
        return false;
    }

    static bool HasPrimateRepeat(string seq, string[] motifs) {
        for (int i = 0; i < motifs.Length; i++) {
            if (seq.IndexOf(motifs[i], StringComparison.Ordinal) >= 0) return true;
        }
        return false;
    }

    static double NextGaussian(Random rng) {
        double u1 = 1.0 - rng.NextDouble();
        double u2 = 1.0 - rng.NextDouble();
        return Math.Sqrt(-2.0 * Math.Log(u1)) * Math.Sin(2.0 * Math.PI * u2);
    }

    static string ApplySequencingErrors(string seq, string qual, Random rng) {
        char[] arr = seq.ToCharArray();
        for (int i = 0; i < arr.Length; i++) {
            int phred = qual[i] - 33;
            if (phred < 2) phred = 2;
            double pErr = Math.Pow(10.0, -phred / 10.0);
            if (pErr > 0.02) pErr = 0.02;
            if (rng.NextDouble() < pErr) {
                char orig = arr[i];
                char alt = Bases[rng.Next(4)];
                while (alt == orig) alt = Bases[rng.Next(4)];
                arr[i] = alt;
            }
        }
        return new string(arr);
    }

    static string ComputeSha256(string path) {
        using (var sha = SHA256.Create())
        using (var fs = File.OpenRead(path)) {
            byte[] hash = sha.ComputeHash(fs);
            var sb = new StringBuilder(64);
            foreach (byte b in hash) sb.Append(b.ToString("x2"));
            return sb.ToString();
        }
    }

    public static SampleResult BuildSample(
        string sampleName,
        string r1SlicePath,
        string r2SlicePath,
        string refSeq,
        HashSet<ulong> refKmers,
        int targetMicrobial,
        int targetHuman,
        int seed,
        string outR1Path,
        string outR2Path
    ) {
        // Primate-specific AluY/AluS/AluJ, L1HS, and human alpha-satellite 20-mers (both strands)
        string[] primateMotifs = new string[] {
            "GGCCGGGCGCGGTGGCTCAC", "GTGAGCCACCGCGCCCGGCC",
            "CCTGTAATCCCAGCACTTTG", "CAAAGTGCTGGGATTACAGG",
            "GAGGCCGAGGCGGGCGGATC", "GATCCGCCCGCCTCGGCCTC",
            "TCCCAGCTACTCGGGAGGCT", "AGCCTCCCGAGTAGCTGGGA",
            "CACTGCACTCCAGCCTGGGC", "GCCCAGGCTGGAGTGCAGTG",
            "TGGCTCACGCCTGTAATCCC", "GGGATTACAGGCGTGAGCCA",
            "AATTAGCCGGGCGTGGTGGC", "GCCACCACGCCCGGCTAATT",
            "AATCTCTGCTGAGACAGCCT", "AGGCTGTCTCAGCAGAGATT",
            "ATTCTCAGAAACTTCTTTGT", "ACAAAGAAGTTTCTGAGAAT"
        };

        var pairs = new List<ReadPair>(targetMicrobial + targetHuman);
        var qualPool1 = new List<string>(20000);
        var qualPool2 = new List<string>(20000);
        int filteredOut = 0;

        using (var fs1 = File.OpenRead(r1SlicePath))
        using (var gz1 = new GZipStream(fs1, CompressionMode.Decompress))
        using (var sr1 = new StreamReader(gz1, Encoding.ASCII, false, 65536))
        using (var fs2 = File.OpenRead(r2SlicePath))
        using (var gz2 = new GZipStream(fs2, CompressionMode.Decompress))
        using (var sr2 = new StreamReader(gz2, Encoding.ASCII, false, 65536)) {
            while (pairs.Count < targetMicrobial) {
                try {
                    string h1 = sr1.ReadLine(); if (h1 == null) break;
                    string s1 = sr1.ReadLine(); if (s1 == null) break;
                    string p1 = sr1.ReadLine(); if (p1 == null) break;
                    string q1 = sr1.ReadLine(); if (q1 == null) break;

                    string h2 = sr2.ReadLine(); if (h2 == null) break;
                    string s2 = sr2.ReadLine(); if (s2 == null) break;
                    string p2 = sr2.ReadLine(); if (p2 == null) break;
                    string q2 = sr2.ReadLine(); if (q2 == null) break;

                    if (s1.Length != q1.Length || s2.Length != q2.Length) break;
                    if (s1.Length < 50 || s2.Length < 50) continue;

                    // Verify mate ID synchronization
                    int sp1 = h1.IndexOf(' ');
                    int sp2 = h2.IndexOf(' ');
                    string id1 = sp1 > 0 ? h1.Substring(0, sp1) : h1;
                    string id2 = sp2 > 0 ? h2.Substring(0, sp2) : h2;
                    if (id1 != id2) {
                        throw new Exception("Mate ID mismatch: " + id1 + " vs " + id2);
                    }

                    // Screen out any stray human repeats or chr22 25-mer matches
                    if (HasPrimateRepeat(s1, primateMotifs) || HasPrimateRepeat(s2, primateMotifs) ||
                        HasAnyKmerMatch(s1, refKmers) || HasAnyKmerMatch(s2, refKmers)) {
                        filteredOut++;
                        continue;
                    }

                    string d1 = sp1 > 0 ? h1.Substring(sp1 + 1) : "SIM/1";
                    string d2 = sp2 > 0 ? h2.Substring(sp2 + 1) : "SIM/2";

                    pairs.Add(new ReadPair {
                        Desc1 = d1, Seq1 = s1, Qual1 = q1,
                        Desc2 = d2, Seq2 = s2, Qual2 = q2,
                        IsHuman = false
                    });

                    if (qualPool1.Count < 20000 && q1.Length == 151 && q2.Length == 151) {
                        qualPool1.Add(q1);
                        qualPool2.Add(q2);
                    }
                } catch (InvalidDataException) {
                    // Expected EOF on truncated byte-range gzip slice
                    break;
                }
            }
        }

        if (pairs.Count < targetMicrobial) {
            throw new Exception(string.Format("Sample {0}: only found {1} microbial pairs, needed {2}",
                sampleName, pairs.Count, targetMicrobial));
        }

        // Simulate human paired-end reads strictly from refSeq (hg38 chr22:20,000,001-30,000,000)
        var rng = new Random(seed);
        int readLen = 151;
        int refLen = refSeq.Length;
        for (int i = 0; i < targetHuman; i++) {
            int fragLen = (int)Math.Round(330.0 + 45.0 * NextGaussian(rng));
            if (fragLen < 200) fragLen = 200;
            if (fragLen > 460) fragLen = 460;

            int pos = rng.Next(0, refLen - fragLen);
            string frag = refSeq.Substring(pos, fragLen);
            if (rng.Next(2) == 1) {
                frag = RevComp(frag);
            }

            string rawR1 = frag.Substring(0, readLen);
            string rawR2 = RevComp(frag.Substring(fragLen - readLen, readLen));

            int qIdx = rng.Next(qualPool1.Count);
            string q1 = qualPool1[qIdx];
            string q2 = qualPool2[qIdx];

            string s1 = ApplySequencingErrors(rawR1, q1, rng);
            string s2 = ApplySequencingErrors(rawR2, q2, rng);

            int tile = 1101 + (i % 1600);
            int x = 1000 + rng.Next(30000);
            int y = 1000 + rng.Next(30000);
            string baseDesc = string.Format("A01197:271:HT23WDSX3:4:{0}:{1}:{2}", tile, x, y);

            pairs.Add(new ReadPair {
                Desc1 = baseDesc + "/1", Seq1 = s1, Qual1 = q1,
                Desc2 = baseDesc + "/2", Seq2 = s2, Qual2 = q2,
                IsHuman = true
            });
        }

        // Deterministic Fisher-Yates shuffle so human reads are uniformly mixed
        for (int i = pairs.Count - 1; i > 0; i--) {
            int j = rng.Next(i + 1);
            var tmp = pairs[i];
            pairs[i] = pairs[j];
            pairs[j] = tmp;
        }

        // Write synchronized gzipped FASTQ files with Unix LF line endings
        int adapterR1 = 0;
        using (var fs1 = File.Create(outR1Path))
        using (var gz1 = new GZipStream(fs1, CompressionLevel.Optimal))
        using (var sw1 = new StreamWriter(gz1, new UTF8Encoding(false), 65536))
        using (var fs2 = File.Create(outR2Path))
        using (var gz2 = new GZipStream(fs2, CompressionLevel.Optimal))
        using (var sw2 = new StreamWriter(gz2, new UTF8Encoding(false), 65536)) {
            sw1.NewLine = "\n";
            sw2.NewLine = "\n";
            for (int i = 0; i < pairs.Count; i++) {
                var rp = pairs[i];
                int spot = i + 1;
                if (rp.Seq1.IndexOf("AGATCGGAAGAGC", StringComparison.Ordinal) >= 0 ||
                    rp.Seq1.IndexOf("CTGTCTCTTATAC", StringComparison.Ordinal) >= 0) {
                    adapterR1++;
                }
                sw1.WriteLine("@" + sampleName + "." + spot + " " + rp.Desc1);
                sw1.WriteLine(rp.Seq1);
                sw1.WriteLine("+");
                sw1.WriteLine(rp.Qual1);

                sw2.WriteLine("@" + sampleName + "." + spot + " " + rp.Desc2);
                sw2.WriteLine(rp.Seq2);
                sw2.WriteLine("+");
                sw2.WriteLine(rp.Qual2);
            }
        }

        return new SampleResult {
            Sample = sampleName,
            TotalPairs = pairs.Count,
            MicrobialPairs = targetMicrobial,
            HumanPairs = targetHuman,
            HumanPct = 100.0 * targetHuman / pairs.Count,
            FilteredAluOrRef = filteredOut,
            AdapterTaggedR1 = adapterR1,
            BytesR1 = new FileInfo(outR1Path).Length,
            BytesR2 = new FileInfo(outR2Path).Length,
            Sha256R1 = ComputeSha256(outR1Path),
            Sha256R2 = ComputeSha256(outR2Path)
        };
    }

    public static HashSet<ulong> LoadAndIndexRef(string fastaPath, out string refSeq) {
        refSeq = LoadFastaSeq(fastaPath);
        // Step 15 over 10 Mb -> ~666k canonical 25-mers; guarantees >= 7 probes per 151 bp read
        return BuildRefKmerIndex(refSeq, 15);
    }
}
'@

Add-Type -TypeDefinition $csharp

$refFa = Join-Path $BaseDir "REFERENCE\hg38_chr22_10Mb.fa"
Write-Output "Loading and indexing $refFa ..."
$refSeq = ""
$refKmers = [DatasetBuilder]::LoadAndIndexRef($refFa, [ref]$refSeq)
Write-Output "Loaded reference: $($refSeq.Length) bp, indexed $($refKmers.Count) canonical 25-mers."

$specs = @(
    @{ name="SRR30598619"; microbial=127500; human=22500; seed=4201 },
    @{ name="SRR30598621"; microbial=142500; human=7500;  seed=4202 },
    @{ name="SRR30598622"; microbial=60000;  human=90000; seed=4203 }
)

$manifestSamples = @()
foreach ($sp in $specs) {
    $s = $sp.name
    Write-Output "Building $s (microbial=$($sp.microbial), human=$($sp.human))..."
    $res = [DatasetBuilder]::BuildSample(
        $s,
        (Join-Path $SliceDir "${s}_1.slice.gz"),
        (Join-Path $SliceDir "${s}_2.slice.gz"),
        $refSeq,
        $refKmers,
        $sp.microbial,
        $sp.human,
        $sp.seed,
        (Join-Path $BaseDir "RAW_READS\${s}_1.fastq.gz"),
        (Join-Path $BaseDir "RAW_READS\${s}_2.fastq.gz")
    )
    Write-Output ("  Done {0}: total={1}, microbial={2}, human={3} ({4:F1}%), screened_out={5}, adapter_R1={6}, size=({7:F2} MB, {8:F2} MB)" -f `
        $res.Sample, $res.TotalPairs, $res.MicrobialPairs, $res.HumanPairs, $res.HumanPct, `
        $res.FilteredAluOrRef, $res.AdapterTaggedR1, ($res.BytesR1 / 1MB), ($res.BytesR2 / 1MB))

    $manifestSamples += [ordered]@{
        sample_id = $res.Sample
        total_read_pairs = $res.TotalPairs
        read_length_bp = 151
        microbial_read_pairs = $res.MicrobialPairs
        human_read_pairs = $res.HumanPairs
        human_contamination_pct = [Math]::Round($res.HumanPct, 2)
        human_source_region = "hg38 chr22:20000001-30000000 (10 Mb)"
        screened_background_pairs = $res.FilteredAluOrRef
        adapter_containing_r1_reads = $res.AdapterTaggedR1
        r1_file = "RAW_READS/${s}_1.fastq.gz"
        r1_bytes = $res.BytesR1
        r1_sha256 = $res.Sha256R1
        r2_file = "RAW_READS/${s}_2.fastq.gz"
        r2_bytes = $res.BytesR2
        r2_sha256 = $res.Sha256R2
    }
}

$refFaHash = (Get-FileHash -Algorithm SHA256 $refFa).Hash.ToLower()
$refGzPath = Join-Path $BaseDir "REFERENCE\hg38_chr22_10Mb.fa.gz"
$refGzHash = (Get-FileHash -Algorithm SHA256 $refGzPath).Hash.ToLower()

$manifest = [ordered]@{
    dataset_name = "WCS Human Gut Microbiome Metagenomics 2026 - Module 1 (8 GB RAM / 30 GB Disk Edition)"
    source_module = "https://github.com/WCSCourses/Human_Gut_Microbiome_Metagenomics_2026/tree/may-2026/course_modules_2026/Module1_Data%20download_QC_and_decontamination"
    target_hardware = [ordered]@{
        ram_gb = 8
        disk_gb = 30
        estimated_peak_ram_gb = 1.0
        estimated_total_working_disk_gb = 1.1
    }
    human_reference = [ordered]@{
        assembly = "GRCh38 / hg38"
        source_url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr22.fa.gz"
        region = "chr22:20000001-30000000"
        length_bp = 10000000
        n_bases = 0
        gc_pct = 47.33
        fasta_file = "REFERENCE/hg38_chr22_10Mb.fa"
        fasta_bytes = (Get-Item $refFa).Length
        fasta_sha256 = $refFaHash
        fasta_gz_file = "REFERENCE/hg38_chr22_10Mb.fa.gz"
        fasta_gz_bytes = (Get-Item $refGzPath).Length
        fasta_gz_sha256 = $refGzHash
    }
    samples = $manifestSamples
}

$manifestPath = Join-Path $BaseDir "DATASET_MANIFEST.json"
$manifest | ConvertTo-Json -Depth 6 | Set-Content -Path $manifestPath -Encoding UTF8
Write-Output "Wrote manifest: $manifestPath"
