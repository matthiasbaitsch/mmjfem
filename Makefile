all: test

.PHONY: test
test:
	julia --color=yes --project -e 'using Pkg; Pkg.test()'
