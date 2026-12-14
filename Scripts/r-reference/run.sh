#!/bin/sh
# Run every R reference script in the pinned r-tests container and record its output.
#
#   Scripts/r-reference/run.sh            # all scripts
#   Scripts/r-reference/run.sh km_scrub   # one script
#
# Uses the same pinned image (SDK/containers/Dockerfile --target r-tests, described by
# SDK/containers/r-validation-env.json) as Scripts/rscript-docker.sh so reference scripts and
# live R agreement tests always share one environment.
#
# The worktree is mounted READ-ONLY at /work; outputs are written on the host:
#   <name>.out.txt          the full run output (values, comparison table, sessionInfo)
#   <name>.sessionInfo.txt  the sessionInfo() section alone
set -eu
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
image=${GENEFOX_R_TEST_IMAGE:-genefox-r-tests:local}
fail() { echo "R reference runner: $*" >&2; exit 1; }
command -v docker >/dev/null 2>&1 || fail 'docker is required; build with: docker build --target r-tests -t genefox-r-tests:local SDK/containers'
docker image inspect "$image" >/dev/null 2>&1 || fail "image '$image' is unavailable; build with: docker build --target r-tests -t genefox-r-tests:local SDK/containers"
names=${*:-"annotation_placement audit_input_pins cbio_smg_tmb_treatment cohort_selection contingency_tests cor_test correlates_scan cox_breslow deg_result_fields dunn_posthoc edger_cpm empirical_cdf exact_p_rule factor_subset fisher_chisq gdc_direct_selection_de gdc_paired_tumor_normal gene_set_overrepresentation gene_set_zero_effect geo_batch_survival geo_collection_counts gsea_walking_sum_es gtex_tissue_pick hclust hclust_sparse_overlap heatmap_normalization_clip histogram_binning hodges_lehmann hodges_lehmann_degenerate hodges_lehmann_one_sample_ties imported_de_enrichment km_median km_median_band_rule km_readout km_risktable km_scrub kruskal_effsize logrank_survdiff mann_whitney_underflow matched_donor_contrast multiomics_cnv_gistic mutation_stratification p_adjust paired_group_comparison paired_wilcoxon parametric_tests pbeta_grid pca_prcomp pearson_cor_test pretty_count_ticks pretty_scatter_ticks rank_statistic_convention real_geo_correlation_scan real_tcga_survival_split real_tcga_tumor_normal_de signature_scoring signature_survival_association spearman_test survival_splits survival_splits_signature_geo tpm_normalizer transcript_isoforms tukey_hsd tumor_normal_completeness tumor_normal_fold_change_suppression tumor_vs_gtex_de_bh uniroot wilcoxon_counts"}
app_commit=$(git -C "$root" rev-parse HEAD 2>/dev/null || true)
for name in $names; do
  out="$here/$name.out.txt"
  if [ -n "${GENEFOX_R_TEST_PLATFORM:-}" ]; then
    docker run --rm --platform "$GENEFOX_R_TEST_PLATFORM" \
      -v "$root":/work:ro -v "$here":/out -w /work \
      -e "GENEFOX_R_RESULT_JSON=/out/$name.result.json" \
      -e "GENEFOX_APP_COMMIT=$app_commit" \
      "$image" \
      Rscript --vanilla "Scripts/r-reference/$name.R" > "$out" 2>&1
  else
    docker run --rm \
      -v "$root":/work:ro -v "$here":/out -w /work \
      -e "GENEFOX_R_RESULT_JSON=/out/$name.result.json" \
      -e "GENEFOX_APP_COMMIT=$app_commit" \
      "$image" \
      Rscript --vanilla "Scripts/r-reference/$name.R" > "$out" 2>&1
  fi
  sed -n '/^## sessionInfo()$/,$p' "$out" | sed '1d' > "$here/$name.sessionInfo.txt"
  printf '%-36s %s\n' "$name" "$(grep -E '^[0-9]+ literal\(s\) compared' "$out" || true)"
done
