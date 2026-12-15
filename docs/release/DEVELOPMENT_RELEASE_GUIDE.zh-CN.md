# 发布到 PyPI

从 `main` 创建正式版标签 `vX.Y.Z`。仅修订文档或发布元数据时可用 `vX.Y.Z.postN`，例如 `v0.1.12.post1`。在 GitHub 上用该标签创建 Release，取消勾选预发布，点击 **Publish release**。

检查通过后，工作流将 wheel 和源码包上传至 PyPI 并附加到 Release，再从同一标签[归档双语文档](../development/DEVELOPMENT.zh-CN.md#发布文档)。评测记录保留实际受测的软件版本。

## 发布前检查 wheel

在 GitHub Actions 手动运行 **Build, Test, and Deploy**，勾选 `build_release_wheels`，留空 `release_tag`。从该次运行的 **Artifacts** 下载各平台已测试的 wheel。

## 恢复中断的正式发布

从 `main` 手动运行同一工作流，将 `release_tag` 设为已发布的稳定标签。工作流确认标签提交属于 `main` 历史、正式 Release 的目标为 `main` 后，从该标签重新构建并发布。

各平台的构建矩阵和发布条件见[GitHub 工作流](../../.github/workflows/ci.yaml)。

## 评测归档

[MolGR v0.1.12](https://github.com/gentle1999/MolGR/releases/tag/v0.1.12) 附有[七库逐例归档](https://github.com/gentle1999/MolGR/releases/download/v0.1.12/molgr-benchmark-f7f8aa007957bd467218062aad5455ae93db9be3.zip)。ZIP 文件名中的提交号标识受测发行版，包内 `deployment/project/` 保存实际运行的脚本和依赖锁文件。

在仓库根目录用 Python ≥3.10 运行[归档脚本](../../scripts/archive_benchmark.py)。`run` 下需保留服务器的 `deployment/`、`results/`、审计表、图表和工作簿，`case-stores/` 指向六份原始输入库。脚本核对文档数字、解压并复算结果，验证通过后将 ZIP 和同名 SHA-256 文件写入 `.local/exports/`。

```bash
run=.local/reports/unified-20261213
python3 scripts/archive_benchmark.py --run "$run" --cases "$run/case-stores"
```

### 为后续版本暂存新归档

按[复现指南](../../benchmarks/dataset_xyz_benchmark/README.zh-CN.md)核验新归档，将 `tested_tag` 设为受测版本的标签。

```bash
commit=$(git rev-parse "${tested_tag:?}^{}")
out=.local/exports
asset="molgr-benchmark-$commit.zip"
(cd "$out" && sha256sum -c "$asset.sha256") &&
  gh release create benchmark-next --draft --title "Frozen benchmark" --notes "$commit" \
    "$out/$asset" "$out/$asset.sha256"
```

正式发布工作流会校验并上传两个附件，成功后重命名暂存草稿。
