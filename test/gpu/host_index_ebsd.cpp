//IndexEBSD with the host (CPU) emulation of the GPU engine linked in place of CUDA:
//runs the GPU indexing path, including --gpu-float, on machines without a GPU (tests only).
//The library is header only (non inline definitions), so this is a single translation unit.
#include "host_engine.hpp"
#include "../../programs/index_ebsd.cpp"
