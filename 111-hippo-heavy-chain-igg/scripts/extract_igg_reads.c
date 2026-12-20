#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char comp(char c) {
    switch(c) {
        case 'A': return 'T'; case 'T': return 'A';
        case 'C': return 'G'; case 'G': return 'C';
        default: return 'N';
    }
}
static void make_rc(const char *s, char *out) {
    size_t n = strlen(s);
    for (size_t i = 0; i < n; i++) out[i] = comp(s[n - 1 - i]);
    out[n] = '\0';
}

int main(void) {
    const char *kmers[] = {
        "CCTGCGAGACCCCG", // H1, G12, G14 CH2 start
        "CCTGTGAGACCCCG", // G10 CH2 start
        "CCTGTGAGACCCTG", // G09 CH2 start
        "CCTGTGAGATCCGG", // G07 CH2 start
        "CCCCTGAGCTCCTC", // G08 CH2 start
        "CCCCTGAGCTCATC", // G11 CH2 start
        "CCCCTGAGCTGCTC", // G15 CH2 start
        "GTCTTCATCTTCCC", // CH2 VFIFPP
        "GTCTTCTCCTTCCC", // G15 CH2 VFSFPP
        "GGTCACCTGCTT",   // CH2 pos93 flank
        "AGTGTGACAGCCCC", // CH1 start (SVTAP)
        "CCTCCACCACGGCC", // CH1 alt start
        "GTGTCTGTGACTGC", // CH1 alt
    };
    int nk = sizeof(kmers) / sizeof(kmers[0]);
    char rcs[32][32];
    for (int i = 0; i < nk; i++) make_rc(kmers[i], rcs[i]);

    char *line = NULL;
    size_t cap = 0;
    ssize_t nread;
    long spot = 0, kept = 0;
    while ((nread = getline(&line, &cap, stdin)) != -1) {
        if (nread > 0 && line[nread-1] == '\n') line[--nread] = '\0';
        spot++;
        if (nread < 40) continue;
        int hit = 0;
        for (int i = 0; i < nk; i++) {
            if (strstr(line, kmers[i]) || strstr(line, rcs[i])) {
                hit = 1;
                break;
            }
        }
        if (hit) {
            kept++;
            size_t mid = (size_t)nread / 2;
            char saved = line[mid];
            line[mid] = '\0';
            printf("%ld\t%s\t", spot, line);
            line[mid] = saved;
            printf("%s\n", line + mid);
        }
    }
    fprintf(stderr, "TOTAL_SPOTS=%ld KEPT_IGG_PAIRS=%ld\n", spot, kept);
    free(line);
    return 0;
}
