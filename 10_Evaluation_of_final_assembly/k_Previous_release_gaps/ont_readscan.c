/*
 * ont_readscan.c — streaming per-read length / mean-QV scan of a FASTQ.
 *
 * For every read prints one line (tab-separated):
 *   len_raw  qv_raw  len_trim  qv_trim
 * qv = -10*log10(mean per-base error probability), the same definition as
 * Workspace/.../Read_Filtering/filter_read_with_stats.py
 * (calculate_mean_error_rate_as_phred_scale).
 * len_trim / qv_trim describe the read after clipping EDGE bp from each end
 * (assembly pipeline: Edge_Trim_Front_1500_Tail_1500); qv_trim = -1 when
 * len_trim == 0.
 *
 * Usage: ont_readscan <in.fastq|-> [edge=1500] | gzip > out.tsv.gz
 * Build: gcc -O3 -o ont_readscan ont_readscan.c -lm
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s in.fastq [edge]\n", argv[0]); return 1; }
    FILE *fp = strcmp(argv[1], "-") ? fopen(argv[1], "r") : stdin;
    if (!fp) { perror(argv[1]); return 1; }
    long edge = argc > 2 ? atol(argv[2]) : 1500;
    static char iobuf[1 << 24];
    setvbuf(fp, iobuf, _IOFBF, sizeof iobuf);
    double perr[256];
    for (int i = 0; i < 256; i++) perr[i] = i >= 33 ? pow(10.0, -(i - 33) / 10.0) : 1.0;

    char *l1 = NULL, *l2 = NULL, *l3 = NULL, *l4 = NULL;
    size_t c1 = 0, c2 = 0, c3 = 0, c4 = 0;
    long n = 0;
    while (getline(&l1, &c1, fp) > 0) {
        ssize_t s2 = getline(&l2, &c2, fp);
        ssize_t s3 = getline(&l3, &c3, fp);
        ssize_t s4 = getline(&l4, &c4, fp);
        if (s2 < 0 || s3 < 0 || s4 < 0 || l1[0] != '@' || l3[0] != '+') {
            fprintf(stderr, "malformed record after %ld reads\n", n); return 2;
        }
        long L = s2; while (L > 0 && (l2[L-1] == '\n' || l2[L-1] == '\r')) L--;
        long Q = s4; while (Q > 0 && (l4[Q-1] == '\n' || l4[Q-1] == '\r')) Q--;
        if (Q != L) { fprintf(stderr, "seq/qual length mismatch at read %ld\n", n); return 3; }
        double sall = 0.0, strim = 0.0;
        long a = edge, b = L - edge;
        for (long i = 0; i < L; i++) {
            double e = perr[(unsigned char)l4[i]];
            sall += e;
            if (i >= a && i < b) strim += e;
        }
        long Lt = b > a ? b - a : 0;
        double qa = L > 0 ? -10.0 * log10(sall / L) : -1.0;
        double qt = Lt > 0 ? -10.0 * log10(strim / Lt) : -1.0;
        printf("%ld\t%.3f\t%ld\t%.3f\n", L, qa, Lt, qt);
        n++;
    }
    fprintf(stderr, "reads=%ld\n", n);
    return 0;
}
