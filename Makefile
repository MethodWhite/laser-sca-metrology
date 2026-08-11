CC      = gcc
CFLAGS  = -O2 -Wall -Wextra -std=c11
LDFLAGS = -lm
BUILD   = build

SRC     = src/c/smi_core.c
BIN     = $(BUILD)/smi_core

.PHONY: all clean test

all: $(BIN)

$(BIN): $(SRC) | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

$(BUILD):
	mkdir -p $(BUILD)

test: all
	./$(BIN) --distance 0.5
	./$(BIN) --distance 10 --coherence 1e3
	./$(BIN) --distance 1000 --coherence 1e3
	./$(BIN) --distance 384400000 --coherence 1e5 --linewidth 1e3 --power 1e-3

clean:
	rm -rf $(BUILD)
