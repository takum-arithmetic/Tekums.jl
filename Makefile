# See LICENSE file for copyright and license details
# Tekums.jl
.POSIX:
.SUFFIXES:
.SUFFIXES: .format .jl

include config.mk

SRC =\
	src/Tekums\

TEST =\
	test/runtests\

SCRIPTS =\
	scripts/format\

all: test

.jl.format:
	@# work around JuliaFormatter not supporting tabs for indentation
	@# by unexpanding a very wide 16-blank-indent
	$(JULIA) $(JULIA_FLAGS) -- "scripts/format.jl" "$<" && unexpand -t 16 "$<" > "$<.temp" && mv -f "$<.temp" "$<" && touch "$@"

format: $(SRC:=.format) $(TEST:=.format) $(SCRIPTS:=.format)

test:
check:
	for s in $(TEST:=.jl); do $(JULIA) $(JULIA_FLAGS) --check-bounds=yes -- "$$s"; done

.PHONY: all test format
