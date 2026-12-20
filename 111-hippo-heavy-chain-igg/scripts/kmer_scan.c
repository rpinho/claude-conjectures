#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    const char *name;
    const char *fwd;
    char rev[64];
    size_t len;
    long count;
} Marker;

static char comp(char c) {
    switch(c) {
        case 'A': return 'T'; case 'T': return 'A';
        case 'C': return 'G'; case 'G': return 'C';
        default: return 'N';
    }
}

static void make_revcomp(const char *s, char *out) {
    size_t n = strlen(s);
    for (size_t i = 0; i < n; i++) out[i] = comp(s[n - 1 - i]);
    out[n] = '\0';
}

int main(int argc, char **argv) {
    long max_reads = (argc > 1) ? atol(argv[1]) : 0; // 0 = unlimited
    Marker markers[] = {
        {"H1_del_bp",     "GCCTGCAGGCCTGCACCTGCCAAC", "", 0, 0},
        {"WT_left_flank", "GCCTGCAGGCCTGCACCGAGCAGA", "", 0, 0},
        {"WT_right_flank","CACTGGGCTCAGACCTGCCAACAC", "", 0, 0},
        {"H1_hinge_AT",   "TGTCCCAAATGCCCAGATAATT",   "", 0, 0},
        {"WT_hinge_GT",   "TGTCCCAAATGCCCAGGTAATT",   "", 0, 0},
        {"H1_CH2_A93",    "GGTCACCTGCTTAGTGGTGGACGTA","", 0, 0},
        {"WT_CH2_G93",    "GGTCACCTGCTTGGTGGTGGACGTA","", 0, 0},
    };
    int nm = sizeof(markers) / sizeof(markers[0]);
    for (int i = 0; i < nm; i++) {
        markers[i].len = strlen(markers[i].fwd);
        make_revcomp(markers[i].fwd, markers[i].rev);
    }

    char *line = NULL;
    size_t cap = 0;
    ssize_t nread;
    long line_no = 0;
    long reads = 0;
    long bases = 0;

    while ((nread = getline(&line, &cap, stdin)) != -1) {
        if ((line_no & 3) == 1) { // FASTQ sequence line
            reads++;
            if (nread > 0 && line[nread-1] == '\n') { line[--nread] = '\0'; }
            bases += nread;
            for (int i = 0; i < nm; i++) {
                if (strstr(line, markers[i].fwd) || strstr(line, markers[i].rev)) {
                    markers[i].count++;
                }
            }
            if (max_reads > 0 && reads >= max_reads) break;
        }
        line_no++;
    }
    printf("reads=%ld\tbases=%ld", reads, bases);
    for (int i = 0; i < nm; i++) {
        printf("\t%s=%ld", markers[i].name, markers[i].count);
    }
    printf("\n");
    free(line);
    return 0;
}
