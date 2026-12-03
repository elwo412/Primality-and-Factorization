CFLAGS ?= -O2 -g
CXXFLAGS ?= -O2 -g
LDLIBS = -lntl -lpari -lgmp
BUILD ?= .
-include local.mk

program := $(BUILD)/main
objects := $(addprefix $(BUILD)/,main.o factor.o qs.o capis.o)
sanitizers := -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer

.PHONY: all cppversion test sanitize bench clean
all cppversion: $(program)

$(program): $(objects)
	$(CXX) $(LDFLAGS) $(EXTRA_LDFLAGS) -pthread -o $@ $^ $(LDLIBS)

$(BUILD)/%.o: %.cpp cppmain.h cmain.h $(MAKEFILE_LIST) | $(BUILD)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -Wall -Wextra -pthread -c -o $@ $<

$(BUILD)/capis.o: capis.c cmain.h $(MAKEFILE_LIST) | $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -std=gnu11 -Wall -Wextra -pthread -c -o $@ $<

$(BUILD):
	mkdir -p $@

test: $(program)
	FACTORIZATION_PROGRAM="$(abspath $(program))" python3 test.py

sanitize:
	$(MAKE) BUILD=.sanitize CFLAGS="-O1 -g $(sanitizers) -fno-pie" \
	    CXXFLAGS="-O1 -g $(sanitizers) -fno-pie" EXTRA_LDFLAGS="$(sanitizers) -no-pie" test

bench: $(program)
	python3 benchmark.py --program $(program)

clean:
	$(RM) $(program) $(objects)
	$(RM) -r .sanitize
