FC = gfortran
FFLAGS = -O3 -march=native
BUILD = build
ALL_FFLAGS = -std=f2018 -Wall -Wextra -fopenmp $(FFLAGS) -J$(BUILD) -I$(BUILD)
PYTHON = python3
CHECK_FLAGS = -O1 -g -fcheck=all -ffpe-trap=invalid,zero,overflow

LIB = $(addprefix $(BUILD)/,lbm.o shapes.o term.o render.o)

$(BUILD)/tinywind: src/main.f90 $(LIB)
	$(FC) $(ALL_FFLAGS) -o $@ $^

$(BUILD)/%.o: src/%.f90 Makefile | $(BUILD)
	$(FC) $(ALL_FFLAGS) -c -o $@ $<

$(BUILD)/test_%: tests/test_%.f90 $(LIB)
	$(FC) $(ALL_FFLAGS) -o $@ $^

$(BUILD)/shapes.o $(BUILD)/render.o: $(BUILD)/lbm.o

$(BUILD):
	mkdir -p $@

test: $(BUILD)/tinywind $(BUILD)/test_physics
	$(BUILD)/test_physics
	sh tests/cli.sh $(BUILD)/tinywind
	$(PYTHON) tests/live.py $(BUILD)/tinywind

test-long: $(BUILD)/test_physics
	$(BUILD)/test_physics long

# Same quick tests with run-time checks on; slower, so kept separate.
test-checked:
	$(MAKE) BUILD=build/checked FFLAGS="$(CHECK_FLAGS)" test

clean:
	rm -rf build

.PHONY: test test-long test-checked clean
.DELETE_ON_ERROR:
