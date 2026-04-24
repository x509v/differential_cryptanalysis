#include "cryptanalysis.h"

#include <errno.h>
#include <stdlib.h>

static const char *output_root = "output";

static void build_path(char *buffer, size_t size, int round) {
    (void)snprintf(buffer, size, "%s/round_%02d.bin", output_root, round);
}

static FILE *open_round_file(int round, const char *mode) {
    char path[128];
    build_path(path, sizeof(path), round);
    return fopen(path, mode);
}

void write_to_file64(uint16_t alpha, uint16_t beta, int round, ACCURACY_TYPE value, int total) {
    FILE *file = open_round_file(round, "rb+");
    if (file == NULL) {
        file = open_round_file(round, "wb+");
    }
    if (file == NULL) {
        fprintf(stderr, "failed to open output file for round %d: %s\n", round, strerror(errno));
        return;
    }

    size_t index = (size_t)alpha * (size_t)total + (size_t)beta;
    if (fseek(file, (long)(index * sizeof(ACCURACY_TYPE)), SEEK_SET) != 0) {
        fprintf(stderr, "failed to seek output file for round %d\n", round);
        fclose(file);
        return;
    }

    fwrite(&value, sizeof(ACCURACY_TYPE), 1, file);
    fclose(file);
}

ACCURACY_TYPE read_from_file64(uint16_t alpha, uint16_t beta, int round) {
    FILE *file = open_round_file(round, "rb");
    ACCURACY_TYPE value = 0.0;
    if (file == NULL) {
        return value;
    }

    size_t index = (size_t)alpha * 256u + (size_t)beta;
    if (fseek(file, (long)(index * sizeof(ACCURACY_TYPE)), SEEK_SET) != 0) {
        fclose(file);
        return 0.0;
    }

    if (fread(&value, sizeof(ACCURACY_TYPE), 1, file) != 1) {
        value = 0.0;
    }
    fclose(file);
    return value;
}

ACCURACY_TYPE read_from_file(uint16_t alpha, uint16_t beta, int round) {
    FILE *file = open_round_file(round, "rb");
    ACCURACY_TYPE value = 0.0;
    if (file == NULL) {
        return value;
    }

    size_t index = (size_t)alpha * 65536u + (size_t)beta;
    if (fseek(file, (long)(index * sizeof(ACCURACY_TYPE)), SEEK_SET) != 0) {
        fclose(file);
        return 0.0;
    }

    if (fread(&value, sizeof(ACCURACY_TYPE), 1, file) != 1) {
        value = 0.0;
    }
    fclose(file);
    return value;
}
