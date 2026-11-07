FC ?= gfortran
FFLAGS ?= -O2 -Wall

check_dirichlet_sbp43r: dirichlet_sbp43r.f90 check_dirichlet_sbp43r.f90
	$(FC) $(FFLAGS) -o $@ $^

run: check_dirichlet_sbp43r
	./check_dirichlet_sbp43r

clean:
	rm -f check_dirichlet_sbp43r *.o *.mod

.PHONY: run clean
