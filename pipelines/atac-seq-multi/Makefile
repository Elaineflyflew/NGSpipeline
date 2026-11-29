# =============================================================================
#  Makefile —— 常用操作入口
#
#    make            显示帮助
#    make doctor     软件体检
#    make status     查看参考数据安装情况
#    make deploy     装齐依赖
#    make test       冒烟测试 + 单元测试 + Snakemake DAG 校验
#    make lint       所有脚本语法检查
# =============================================================================
SHELL  := /bin/bash
PIPE   := bin/atac-multi
DEPLOY := deploy/deploy.sh
SHEET  ?= config/samples.tsv

.PHONY: help doctor status deploy test test-bash test-smk lint clean-results \
        env genome bt2 annotation blacklist homer check dry

help:
	@echo "atac-multi —— ATAC-seq 多样本 / 多组别差异分析流水线"
	@echo ""
	@echo "  make check         体检：工具 + 参考数据 + 样本表（不跑数据）"
	@echo "  make dry           打印全流程命令，不执行"
	@echo "  make doctor        软件体检（已装了什么、还缺什么）"
	@echo "  make status        查看参考数据安装情况"
	@echo "  make env           只补装缺失的软件"
	@echo "  make genome        下载参考基因组 fasta"
	@echo "  make bt2           建 bowtie2 索引（约 1 小时）"
	@echo "  make annotation    下载 GENCODE GTF"
	@echo "  make blacklist     下载 ENCODE 黑名单"
	@echo "  make homer         安装 HOMER + hg38（⑫⑬⑮ 要用）"
	@echo "  make deploy        全部安装"
	@echo "  make test          冒烟 + 单测 + Snakemake DAG 校验"
	@echo "  make lint          语法检查"
	@echo "  make clean-results 删除 results/（不动 reference/）"
	@echo ""
	@echo "跑数据（bash 版）："
	@echo "  $(PIPE) -i $(SHEET) -t 20"
	@echo "跑数据（Snakemake 版）："
	@echo "  bash run_workflow.sh -j 20"

doctor:
	@bash $(DEPLOY) doctor

status:
	@bash $(DEPLOY) status

check:
	@$(PIPE) -i $(SHEET) --check

dry:
	@$(PIPE) -i $(SHEET) --dry-run

env:
	@bash $(DEPLOY) env

genome:
	@bash $(DEPLOY) genome

bt2:
	@bash $(DEPLOY) bt2

annotation:
	@bash $(DEPLOY) annotation

blacklist:
	@bash $(DEPLOY) blacklist

homer:
	@bash $(DEPLOY) homer

deploy:
	@bash $(DEPLOY) all

test: test-bash test-smk

test-bash:
	@bash tests/smoke_test.sh
	@bash tests/run_tests.sh

test-smk:
	@bash tests/smk_dryrun.sh

lint:
	@for f in bin/atac-multi src/*.sh deploy/*.sh config/atac-multi.conf tests/*.sh run_workflow.sh; do \
		printf '%-34s' "$$f"; bash -n "$$f" && echo OK || exit 1; \
	done

clean-results:
	@rm -rf results
	@echo "已删除 results/"
