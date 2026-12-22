# Portable Self-Contained Makefile for Exact Q(sqrt(5)) 3D Translative I_h Polytopes (D1 v2)
# Supports macOS (clang++ / g++-15) and Linux x86_64/arm64 with ZERO hardcoded paths.

CXX      ?= c++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -Werror -frounding-math -ffp-contract=off -pthread
PYTHON   ?= python3
SYM_PY   ?= $(PYTHON)
OBJDUMP  ?= objdump
NM       ?= nm
THREADS  ?= 4
DEG_HALF ?= 17
TECTONIC ?= tectonic
CERT_LOGDIR ?= replay_logs

SHA256_CMD := $(shell command -v sha256sum >/dev/null 2>&1 && echo "sha256sum" || echo "shasum -a 256")
BODIES     := dodecahedron icosahedron

.PHONY: all headers build audit-fma verify-exact verify-quadrature test-soundness test-neg certify paper verify-all verify-release clean

all: build audit-fma

headers:
	@for b in $(BODIES); do \
	  $(PYTHON) -I gen_ih_headers.py certs/cert_$${b}_ih_d$(DEG_HALF).json certs/cert_$${b}_ih_d$(DEG_HALF).h || exit 1; \
	done

build:
	@S_SHA=$$($(SHA256_CMD) certify_ih_3d.cpp | awk '{print $$1}'); \
	for b in $(BODIES); do \
	  H_SHA=$$($(SHA256_CMD) certs/cert_$${b}_ih_d$(DEG_HALF).h | awk '{print $$1}'); \
	  $(CXX) $(CXXFLAGS) -I. -DCERT_HEADER=\"certs/cert_$${b}_ih_d$(DEG_HALF).h\" \
	    -DCERT_HDR_SHA256=\"$$H_SHA\" -DCERT_SRC_SHA256=\"$$S_SHA\" \
	    certify_ih_3d.cpp -o certify_$${b}_ih_d$(DEG_HALF) -lm || exit 1; \
	done

audit-fma: build
	$(PYTHON) -I -S -B audit_fma.py --test
	@for b in $(BODIES); do \
	  $(PYTHON) -I -S -B audit_fma.py ./certify_$${b}_ih_d$(DEG_HALF) $(OBJDUMP) $(NM) || exit 1; \
	done

verify-exact:
	@for b in $(BODIES); do \
	  $(PYTHON) -I verify_exact_ih.py certs/cert_$${b}_ih_d$(DEG_HALF).json certs/cert_$${b}_ih_d$(DEG_HALF).h || exit 1; \
	done

verify-quadrature:
	@for b in $(BODIES); do \
	  $(SYM_PY) -I -B verify_quadrature_ih.py certs/cert_$${b}_ih_d$(DEG_HALF).json || exit 1; \
	done

test-soundness:
	@for b in $(BODIES); do \
	  $(CXX) $(CXXFLAGS) -I. -DCERT_HEADER=\"certs/cert_$${b}_ih_d$(DEG_HALF).h\" \
	    test_soundness_ih.cpp -o test_soundness_$${b} -lm || exit 1; \
	  ./test_soundness_$${b} || exit 1; \
	done

test-neg:
	CXX=$(CXX) DEG_HALF=$(DEG_HALF) $(PYTHON) -I test_negative_controls_ih.py

certify: verify-exact build audit-fma
	@mkdir -p $(CERT_LOGDIR)
	@for b in $(BODIES); do \
	  ./certify_$${b}_ih_d$(DEG_HALF) --threads $(THREADS) --log $(CERT_LOGDIR)/cert_$${b}_ih_d$(DEG_HALF).log || exit 1; \
	done
	$(PYTHON) -I verify_cert_logs_ih.py . $(CERT_LOGDIR) --deg-half $(DEG_HALF) --bin-dir . --compare-logdir logs

paper:
	cd paper && SOURCE_DATE_EPOCH=1797897600 $(TECTONIC) -Z deterministic-mode translative_3d_ih_v2.tex

verify-all:
	$(PYTHON) -I verify_all_ih.py --deg-half $(DEG_HALF) --sym-python $(SYM_PY) --cxx $(CXX) --threads $(THREADS) --logdir logs

verify-release:
	$(SHA256_CMD) -c SHA256SUMS.txt
	$(MAKE) DEG_HALF=$(DEG_HALF) SYM_PY=$(SYM_PY) CXX=$(CXX) THREADS=$(THREADS) verify-all
	$(MAKE) clean

clean:
	rm -f certify_dodecahedron_ih_d15 certify_icosahedron_ih_d15 \
	      certify_dodecahedron_ih_d17 certify_icosahedron_ih_d17 \
	      test_soundness_dodecahedron test_soundness_icosahedron
	rm -rf __pycache__ replay_logs
