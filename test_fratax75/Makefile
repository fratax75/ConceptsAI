help:
	@echo "make function=name dir=dir"

ifdef function
	make build
endif

BASE=$(HOME)/Desktop/ConceptsAI

CXXOPTS=-std=c++20 -O2 -Wall -Wextra -Wpedantic
INCL=-I $(BASE)/include -I $(BASE)/tests


build:
	g++ $(CXXOPTS) $(INCL) $(BASE)/tests/test_$(function).cpp $(BASE)/src/$(function).cpp -o $(dir)/$(function)
