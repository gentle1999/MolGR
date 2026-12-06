# 发布到 PyPI

为稳定版本创建形如 `vX.Y.Z` 的标签，在 GitHub 上以该标签创建 Release。目标分支选 `main`，取消勾选预发布，再点击 **Publish release**。检查通过后，工作流将 wheel 和源码包上传至 PyPI，并附加到该 Release。

包成功发布到 PyPI 后，发布流程从同一标签归档双语文档。[文档版本与归档](../development/DEVELOPMENT.zh-CN.md#发布文档)

## 发布前检查 wheel

在 GitHub Actions 手动运行 **Build, Test, and Deploy**，勾选 `build_release_wheels`，将 `release_tag` 留空。工作流构建并测试各平台的 wheel，完成后可在该次运行的 Artifacts 中下载检查。

## 恢复中断的正式发布

如果正式 Release 已发布，但构建或上传中断，从 `main` 手动运行同一工作流，将 `release_tag` 设为该 Release 的实际标签。工作流会验证标签提交属于 `main` 的历史，且对应的 Release 已正式发布、目标为 `main`，随后从标签指向的提交重新构建并发布。

各平台的构建矩阵和发布条件见[GitHub 工作流](../../.github/workflows/ci.yaml)。

## 为下一次正式发布准备评测附件

五库 Top-k 评测使用已经核验的 ZIP 和同名 SHA-256，文件名中的提交号为受测版本。先在归档所在目录校验，再交给发布队列。

```bash
commit=be425cfcfbce2bdcbeaf37411b920316a19d53e3
out=.local/exports
(cd "$out" && sha256sum -c "molgr-benchmark-$commit.zip.sha256")
gh release create benchmark-next --draft --title "Frozen benchmark" --notes "$commit" \
  "$out/molgr-benchmark-$commit.zip" "$out/molgr-benchmark-$commit.zip.sha256"
```

发布流程在下一个正式 Release 校验并上传这两个文件，成功后重命名暂存草稿。草稿中的附件在正式发布前仅对具有仓库写权限的用户可见。

更早的七方法单图评测使用下列导出命令。将 `commit`、`cases` 和 `results` 设为对应版本和运行目录。

```bash
python -m benchmarks.dataset_xyz_benchmark.freeze --commit "$commit" --out "$out" \
  --dataset geom-qm9 "$cases/qm9.sqlite" "$results/geom-qm9" \
  --dataset geom-drugs "$cases/drugs.sqlite" "$results/geom-drugs" \
  --dataset borylxat "$cases/borylxat.sqlite" "$results/borylxat" \
  --dataset tmqmg-corrected "$cases/tmqmg.sqlite" "$results/tmqmg-corrected" \
  --dataset bde "$cases/bde.sqlite" "$results/bde"
```
