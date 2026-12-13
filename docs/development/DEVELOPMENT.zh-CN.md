# 构建与测试

## 编译环境

从源码运行 MolGR 需要 uv、CMake 3.15 或更高版本、C++17 编译器，以及与解释器匹配的 Python 开发头文件。构建过程从当前 Python 环境的 Open Babel 包中读取头文件和库。各平台使用的包见[构建依赖](../../pyproject.toml)。

在仓库根目录安装开发依赖，编译可编辑扩展并检查导入。

```bash
uv sync --dev --no-install-project
uv pip install -e . --no-build-isolation
uv run --no-sync python -c "import molgr._core"
```

修改 C++ 实现或 pybind11 绑定后，重新执行第二步。绑定签名变化时，运行 `make stubs` 更新类型存根。

## 运行测试

PR 在 Linux、macOS 和 Windows 上测试 Python 3.8–3.14，共 21 个组合。常规测试覆盖两个后端、公开图判定接口、代表性 SMILES 和清单中每种金属恢复机制。GitHub Actions 按模块汇总用例数、跳过数、失败数和耗时（含夹具准备与清理）。

以下命令运行常规检查。完整测试用 `uv run --no-sync python -m pytest`，另含全量样例、旧版 Python 判定器回归、压力测试和覆盖率统计。

```bash
uv run ruff check src
uv run ruff format --check src
uv run --no-sync python -m pytest --no-cov -m "not exhaustive and not stress"
```

如果改动涉及候选生成、评分或并行执行，请参阅[后端验证](backend-validation.zh-CN.md)。

## 构建与预览文档站

在仓库根目录用独立的 Python 3.11 环境预览双语文档。构建使用锁定的依赖和已有插图。

```bash
uv run --isolated --locked --only-group docs --python 3.11 mkdocs serve
```

打开终端显示的地址。新增页面时，把英文文件加入 [mkdocs.yml](../../mkdocs.yml) 的 `nav`，中文文件在同目录命名为 `原文件名.zh-CN.md`。提交前运行 `uv run --isolated --locked --only-group docs --python 3.11 mkdocs build --strict`。

## 发布文档

面向 `main` 或 `develop` 的 PR 会严格构建双语站点。页首菜单可切换版本和语言。

| 入口 | 内容 | 更新时间 |
| --- | --- | --- |
| `baseline/` | 这套双语文档首次合入 `main` 时的快照，也是站点可追溯的最早版本 | 首次归档一次，之后固定 |
| `dev/` | `main` 上的开发文档 | 文档或构建输入合入 `main` 时 |
| `vX.Y.Z/` | 对应稳定版的中英文文档 | 包发布到 PyPI 后首次归档 |
| `latest/` | 指向已归档的最高稳定版本 | 随对应版本更新 |

**Baseline** 始终从首次合入的提交构建。菜单显示短提交号，`versions.json` 的 `properties.commit` 保存完整 SHA。正式版的该字段指向软件标签提交。文档单独更新时，`properties.docs_commit` 记录文档源码提交。

首页在首个正式版快照发布前指向 `dev/`，之后指向 `latest/`。引用基线 API 用 `baseline/zh-CN/docs/reference/api.html`，正式版将 `baseline` 换为完整标签。源码链接指向构建提交。更早的版本见 [Git 标签](https://github.com/gentle1999/MolGR/tags)。

首次部署在 **Settings → Pages → Build and deployment → Source** 选择 **GitHub Actions**。若 `github-pages` 限制部署来源，允许 `main` 和稳定版标签。

重试时在 **Actions → Documentation → Run workflow** 选择 `main`。`release_tag` 留空更新开发文档，填写已发布的稳定标签恢复对应版本。重试复用已归档的快照。[文档工作流](../../.github/workflows/docs.yml)
