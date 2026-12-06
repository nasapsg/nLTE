CC ?= gcc
CFLAGS ?= -O3 -Wall -Wextra -pedantic
LDFLAGS ?=
LDLIBS ?= -lm -pthread

SOLVER_SRC ?= nlte_solver.c
SOLVER_BIN ?= nlte_solver

all: solver

solver: $(SOLVER_BIN)

$(SOLVER_BIN): $(SOLVER_SRC)
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

clean:
	rm -f $(SOLVER_BIN)
