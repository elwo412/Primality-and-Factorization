CFLAGS ?= -O2 -g
CXXFLAGS ?= -O2 -g
LDLIBS = -lntl -lpari -lgmp
-include local.mk

.PHONY: all cppversion test clean
all cppversion: main

main: main.o qs.o capis.o
	$(CXX) $(LDFLAGS) -pthread -o $@ $^ $(LDLIBS)

%.o: %.cpp cppmain.h cmain.h
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -Wall -Wextra -pthread -c -o $@ $<

capis.o: capis.c cmain.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -std=gnu11 -Wall -Wextra -pthread -c -o $@ $<

test: main
	python3 test.py

clean:
	$(RM) main main.o qs.o capis.o
