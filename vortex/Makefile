include ../Makefile.include

main: main.o $(OBJECT)
	rm -f statistics.dat
	$(CXX) $? $(LFLAGS) -lfftw3

$(OBJECT) main.o: $(HEADERS)

clean:
	make -C .. clean
