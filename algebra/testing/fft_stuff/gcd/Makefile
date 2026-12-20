TARGET=half-gcd.cpp
roll: deb
	ASAN_OPTIONS=verbosity=0:malloc_context_size=5 ./a.out
deb:
	deb $(TARGET)
# 	g++ -O2 -DOSVARP $(TARGET)