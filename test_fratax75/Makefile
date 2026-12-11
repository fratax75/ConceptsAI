help:
	@echo "make function=name"

ifdef function
	make build
endif

BASE=$(HOME)/Desktop/ConceptsAI

CXXOPTS=-std=c++20 -O2 -Wall -Wextra -Wpedantic
INCL=-I $(BASE)/include -I $(BASE)/tests

LOWER = $(shell echo "$(function)" | tr '[:upper:]' '[:lower:]')
build:
	g++ $(CXXOPTS) $(INCL) $(BASE)/tests/test_$(function).cpp $(BASE)/src/$(function).cpp -o $(LOWER)
