.PHONY: install pharmcat frontend test demo serve docker

install:            ## Python package + dev tools
	pip install -r requirements.lock && pip install -e ".[dev,api]"

pharmcat:           ## PharmCAT jar (needs Java 17+)
	./scripts/install_pharmcat.sh

frontend:           ## compile the TypeScript UI into frontend/dist
	cd frontend && npm install && npm run build

test:
	pytest -q

demo:               ## end-to-end on the bundled HG001 subset (needs internet for GRCh38 + VEP)
	pgx fetch giab HG001
	pgx analyze -i data/samples/HG001_giab_pgx.vcf.gz -b data/references/HG001_GRCh38_v4.2.1_benchmark.bed

serve:
	pgx serve

docker:
	docker build -t pgx-intelligence .
