# ggMod shinyapps.io 部署

线上应用: <https://ggmod.shinyapps.io/ggmod-demo/> (账号 `ggmod`, appId 18340082)。
应用源码唯一在 `inst/webui/`;本目录只放部署专用材料,`deploy/bundle/` 是每次部署自动组装的生成物(gitignore)。

## 目录

| 路径 | 进 git | 说明 |
|------|--------|------|
| `app.R` | 是 | shinyapps 入口:把 `prebuilt/ggMod_lib.tar.gz` 解包进 tempdir 并前置 `.libPaths()` |
| `DESCRIPTION` | 是 | 声明 R 版本窗口 (>=4.2,<4.6) 与依赖,rsconnect 构建时据此装 CRAN/Bioc 依赖 |
| `demo_enrich_regions.bed` | 是 | chr17 走查区 20 个窄 tile;bundle 里存在时 Examples 的 enrich 示例自动种入 enr_regions |
| `fixtures/` | 否 | 迷你 `test/` 子集 (6.8 MB,重新抽样过的 BAM/VCF/GTF/bigWig),2026-11-02 从 `../ggMod_shinyapp/test/` 收编,无法从本地 13 GB `test/` 直接拷贝复现 |
| `prebuilt/ggMod_lib.tar.gz` | 否 | 预编译 ggMod 包(含 .so);deploy.R 校验版本与仓库一致 |
| `build_lib.sh` | 是 | 在 `rocker/r-ver:4.6.2` 容器里重建预编译库(与线上运行时同 R 版本);依赖缓存在 podman 卷 `ggmod_buildlib`,首跑装依赖约 15-30 分钟 |
| `deploy.R` | 是 | 组装 `bundle/` 并 rsconnect 部署;`--dry` 只组装,`--force` 跳过版本校验 |
| `bundle/` | 否 | 生成物(含 rsconnect 的 manifest.json) |

## 一次性配置

本机若无凭证,先在 shinyapps.io 后台 Tokens 页拿 token/secret:

```r
rsconnect::setAccountInfo(name = "ggmod", token = "<TOKEN>", secret = "<SECRET>")
```

## 更新流程

只改 WebUI(`inst/webui/` 的 R/www 文件):

```sh
Rscript deploy/deploy.R
```

改了 ggMod 包本体(R 或 C,版本号随之 bump):先重建预编译库再部署——

```sh
bash deploy/build_lib.sh
Rscript deploy/deploy.R
```

`deploy.R` 组装时校验 `prebuilt/ggMod_lib.tar.gz` 里的版本与仓库 `DESCRIPTION` 一致,不一致会拒绝部署;只改了 webui、不想动库时不会被卡(库版本不变)。

## 注意

- 线上运行时为 R 4.6.2、镜像 glibc ≥ 2.38(2026-11-24 实测:本机 Arch 构建的 tar.gz 加载成功)。因此预编译库须用 R 4.6.x 构建——`build_lib.sh` 锁定 `rocker/r-ver:4.6.2` 保证 ABI 一致。
- rsconnect 1.11+ 的 renv 快照无法处理本地源安装的 ggMod(unknown source 预检失败),`deploy.R` 的对策:部署前在 bundle 内生成 renv.lock 并剔除 unknown 条目(ggMod 由预编译库提供,不进 manifest),rsconnect 随之走 lockfile 直读分支。
- bundle 会带 `demo_enrich_regions.bed` 与 `test/`(fixtures),线上 Examples 与 Analysis 演示由此可用;`run_webui()` 本地启动时无这些文件,不受影响。
