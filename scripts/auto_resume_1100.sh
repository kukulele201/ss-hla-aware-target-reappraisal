#!/bin/bash
# One-shot auto-resume of SS Layer 2 (Tasks 8→11), launched by cron at 11:00.
# Self-disables (removes its own crontab line) so it never double-fires.
# Everything logged to logs/auto_resume_1100.log. Cancel anytime: crontab -e (delete the line)
#   or: crontab -l | grep -v auto_resume_1100 | crontab -

set -u
PROJ="/mnt/data3t/ss综合征"
LOG="$PROJ/logs/auto_resume_1100.log"
mkdir -p "$PROJ/logs"

# --- one-shot guard: remove this job from crontab immediately ---
crontab -l 2>/dev/null | grep -v 'auto_resume_1100.sh' | crontab - 2>/dev/null

export HOME=/home/xu2
export PATH="$HOME/.local/bin:$HOME/.nvm/versions/node/v24.15.0/bin:$HOME/miniconda3/bin:/usr/local/bin:/usr/bin:/bin"

{
  echo "=================================================================="
  echo "[auto-resume] START $(date '+%F %T %Z')"
  echo "=================================================================="
} >> "$LOG" 2>&1

cd "$PROJ" || { echo "[auto-resume] cannot cd $PROJ" >> "$LOG"; exit 1; }
source "$HOME/miniconda3/etc/profile.d/conda.sh" 2>/dev/null && conda activate bindeath 2>/dev/null

read -r -d '' PROMPT <<'EOF'
你是在无人值守的自动续跑会话里恢复 SS Layer 2（Sjögren 遗传学）工作。项目目录 /mnt/data3t/ss综合征，conda 环境 bindeath。

【第一步·必读】按顺序读：PROGRESS.md（尤其 "TASK 8 READY-TO-DISPATCH" 段，所有数据路径和方案已备好，勿重新 recon）、.superpowers/sdd/progress.md（ledger，任务真相源）、docs/superpowers/plans/2026-06-30-ss-layer2-genetics.md（Task 8/9/10/11 定义）、number_provenance.md。git log --oneline 看最近提交。

【已锁定决策】3 个 MHC passers（HLA-E/BTN2A1/BTN3A2）= Tier3/排除，作为 HLA 单倍型混淆处理，写法见 PROGRESS.md。Task 9 直接实现，不要再问、不要重新评估。

【目标】按 subagent-driven-development 流程，自动跑完 Task 8 → 9 → 10 → 11：
- Task 8: GTEx/eQTLGen 方向一致性 + pSMR/eSMR HEIDI（CD40/SH2B3/STAT4）。GTEx Whole_Blood 全盘缺失→血液用 eQTLGen full-cis。SMR "strengthens, does not gate"，BESD 建不出就 besd_unavailable+NA，靠 coloc 判。输出 results/validation/ss_gtex_concordance.tsv 和 ss_smr_heidi.tsv。
- Task 9: 分层靶点表（promotion gate）。MHC passers 按上面决策=Tier3/排除。CD40=最佳桥（PP.H4=0.697,Tier2）。诚实分层，无 Tier1 就说无。
- Task 10: 复制（Khatri 2022 Nat Commun SS GWAS），non-blocking，做不动就记录并跳过。
- Task 11: 汇总 + 更新 number_provenance.md。

【纪律·硬规则】
1) 数据取数纪律：任何 cited number 先列全列名再取，禁止脑补列名；score 类列必须溯源；每个 cited number 进 number_provenance.md（文件+列名+复现命令）。
2) 诚实报告：coloc 不过就说不过，SMR 建不出就说建不出，别编数字、别夸大。这个项目的核心就是避开 HLA/pleiotropy 假阳性陷阱。
3) 每个 Task 完成：更新 .superpowers/sdd/progress.md ledger + git commit（commit message 末尾加 Co-Authored-By: Claude Opus 4.8 (1M context) <noreply@anthropic.com>）。
4) Peer review：每个 Task 代码改完后，尽量走 codex 审查（Agent subagent_type="codex:codex-rescue" 或 /codex:review），修 Critical/Important。codex 不可用就用 opus 自审并记录。
5) 全程无人值守：不要停下来问用户，遇到阻塞就记录到 ledger 并继续下一个可做的 Task。所有关键决策写进 commit message 和 PROGRESS.md。

【收尾】全部跑完后，在 PROGRESS.md 顶部写一段 "AUTO-RUN 2026-07-01 结果摘要"：每个 Task 的状态、关键数字、遇到的阻塞、需要用户回来看的地方。然后 git commit。

开始。
EOF

/home/xu2/.local/bin/claude -p "$PROMPT" \
  --model opus \
  --dangerously-skip-permissions \
  --add-dir "$PROJ" \
  >> "$LOG" 2>&1

echo "[auto-resume] END $(date '+%F %T %Z') exit=$?" >> "$LOG" 2>&1
