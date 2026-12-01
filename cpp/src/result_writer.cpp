#include "workflow.hpp"
namespace fsb {
void write_audits(const fs::path &dir,
                  const std::vector<const FitAudit *> &audits,
                  const FitOptions &o, const string &prefix) {
  write_file(dir / (prefix + "pcg_summary.tsv"), [&](std::ostream &f) {
    f << "context\tsolver\tvarcomp\tn_train\trhs\tmatvec\tmax_iterations\tmax_"
         "true_residual_over_tolerance\tprojected_residual_over_"
         "tolerance\torthogonality_over_tolerance\tprobes\tslq_matvec\ttheta_"
         "evaluations\ttrace_se_g\ttrace_se_e\ttrace_identity_error\tlogdet_"
         "se\tpaired_lik_se\tslq_depth_delta_per_n\tlogratio_se\tprec_"
         "seconds\toperator_s\testimation_s\tgls_s\tpredict_s\tvector_"
         "workspace_mib\tinitial_Vu\tinitial_"
         "Ve\tpreconditioner\tprec_rank\tzero_rhs\tresidual_restarts\tcentered_"
         "solves\trtol\tatol\tprobe_seed\tprobe_solver\ttrace_"
         "stride\tupdates\tcross_rhs\tstatus\trequested_Vu\trequested_"
         "Ve\tlikelihood_comparison_s\tmode_policy\tstage\tactual_design_"
         "panel\n";
    for (auto *audit : audits) {
      const auto &a = *audit;
      f << a.context << '\t' << o.solver << '\t' << o.varcomp << '\t' << a.n
        << '\t' << a.rhs << '\t' << a.matvec << '\t' << a.max_iterations << '\t'
        << a.residual_ratio << '\t' << a.projected_residual << '\t'
        << a.orthogonality << '\t' << a.probes << '\t' << a.slq_matvec << '\t'
        << a.trials << '\t' << std::scalbn(a.trace_se_g, -2 * a.scale_exponent)
        << '\t' << std::scalbn(a.trace_se_e, -2 * a.scale_exponent) << '\t'
        << a.trace_identity_error << '\t' << a.logdet_se << '\t' << a.paired_se
        << '\t' << a.depth_error << '\t' << a.logratio_se << '\t'
        << a.prec_seconds << '\t' << a.operator_seconds << '\t'
        << a.estimation_seconds << '\t' << a.gls_seconds << '\t'
        << a.predict_seconds << '\t' << a.workspace_mib << '\t' << a.initial_vu
        << '\t' << a.initial_ve << '\t' << o.preconditioner << '\t'
        << a.prec_rank << '\t' << a.zero_rhs << '\t' << a.residual_restarts
        << '\t' << a.centered_solves << '\t' << o.rtol << '\t' << o.atol << '\t'
        << o.seed << '\t' << (o.probe_lanczos ? "lanczos+pcg-check" : "pcg")
        << '\t' << o.record_every << '\t' << a.updates << '\t' << a.cross_rhs
        << '\t' << a.status << '\t' << o.initial_g << '\t' << o.initial_e
        << '\t' << a.comparison_seconds << '\t'
        << (o.trace == "hutchinson"
                ? (o.compare_interiors ? "compare" : "local")
                : "exact")
        << '\t' << (a.stage.empty() ? "fit" : a.stage) << '\t'
        << a.actual_design_panel << '\n';
    }
  });
  write_file(dir / (prefix + "reml_trace.tsv"), [&](std::ostream &f) {
    f << "context\testimator\ttrace\titeration\tVu\tVe\tcontrast_loglik\tscore_"
         "g\tscore_e\tstep\tbacktracks\tAI_rcond\tprobes\tpaired_se\tdepth_"
         "error_per_n\tAI_rank\tstatus\tpaired_face_gain\tface_"
         "matvec\tcomparison_rhs\n";
    for (auto *audit : audits) {
      const auto &a = *audit;
      for (auto &r : a.steps)
        f << a.context << '\t' << o.varcomp << '\t' << o.trace << '\t'
          << r.iteration << '\t' << std::scalbn(r.g, 2 * a.scale_exponent)
          << '\t' << std::scalbn(r.e, 2 * a.scale_exponent) << '\t'
          << (r.lik -
              double(a.n - a.fixed_rank) * a.scale_exponent * std::log(2.))
          << '\t' << std::scalbn(r.sg, -2 * a.scale_exponent) << '\t'
          << std::scalbn(r.se, -2 * a.scale_exponent) << '\t' << r.step << '\t'
          << r.backtracks << '\t' << r.condition << '\t' << r.probes << '\t'
          << r.paired_se << '\t' << r.depth_error << '\t'
          << (r.information_rank < 0 ? "NA"
                                     : std::to_string(r.information_rank))
          << '\t' << r.status << '\t' << r.face_gain << '\t' << r.face_matvec
          << '\t' << r.comparison_rhs << '\n';
    }
  });
}
namespace {
const char *raw_distance_method(const PdBlock &b) {
  if (b.analytic_raw_change)
    return "analytic_jitter";
  return std::isfinite(b.raw_change_f) ? "matrix_difference" : "unavailable";
}
} // namespace
const char *policy_name(PdPolicy policy) {
  return policy == PdPolicy::strict ? "strict" : "nearPD";
}
void write_pd(const fs::path &dir, const Fusion &fusion, PdPolicy policy) {
  write_file(dir / "pd.tsv", [&](std::ostream &f) {
    f << "block\tpolicy\taction\tjitter\titerations\tconverged\tmin_eigen_raw"
         "\tmin_eigen_used\tnormF\trelative_normF\tmax_abs_change\trel_"
         "tol\tscope\tused_minus_raw_normF\tused_minus_raw_relative_normF"
         "\tused_minus_raw_max_abs\traw_distance_method\n";
    auto optional_value = [&](double x) {
      if (std::isfinite(x))
        f << x;
      else
        f << "NA";
    };
    for (const auto &d : fusion.pd_blocks) {
      f << d.block << '\t' << policy_name(policy) << '\t'
        << (d.projected ? "nearPD" : "jitter") << "\t1e-6\t" << d.iterations
        << '\t' << (d.projected ? "1" : "NA") << '\t';
      optional_value(d.min_raw);
      f << '\t';
      optional_value(d.min_used);
      f << '\t' << d.norm_f << '\t' << d.relative_norm_f << '\t'
        << d.max_abs_change << '\t';
      optional_value(d.rel_tol);
      f << "\tfull\t";
      optional_value(d.raw_change_f);
      f << '\t';
      optional_value(d.raw_relative_f);
      f << '\t';
      optional_value(d.raw_max_change);
      f << '\t' << raw_distance_method(d) << '\n';
    }
  });
}
void write_kernel_impact(std::ostream &out, const Fusion &k, bool header) {
  if (header) {
    out << "\tk_pd_action\tk_projection_relative_normF\tk_used_minus_raw_normF"
           "\tk_used_minus_raw_relative_normF\tk_used_minus_raw_max_abs\tk_raw_"
           "distance_method";
    return;
  }
  auto it = std::find_if(k.pd_blocks.begin(), k.pd_blocks.end(),
                         [](const PdBlock &b) { return b.block == "K"; });
  require(it != k.pd_blocks.end(), "missing final K certificate");
  out << '\t' << (it->projected ? "nearPD" : "jitter") << '\t'
      << it->relative_norm_f;
  for (double value :
       {it->raw_change_f, it->raw_relative_f, it->raw_max_change}) {
    out << '\t';
    if (std::isfinite(value))
      out << value;
    else
      out << "NA";
  }
  out << '\t' << raw_distance_method(*it);
}
void write_fusion_audit(const fs::path &dir, const Fusion &k, PdPolicy policy,
                        BCalibration calibration, const string &mode,
                        RunLog *log) {
  const auto &c = k.calibration;
  constexpr double caution = 1e-8;
  if (log && c.s < 0)
    log->warn("B calibration has negative slope; the calibrated omics "
              "covariance may be indefinite");
  if (log && c.o_gap_scaled <= caution)
    log->warn("B calibration: small dimensionless omics moment gap; slope is "
              "sensitive to perturbations");
  if (log && c.g_gap_scaled <= caution)
    log->warn("B calibration: small dimensionless genomic moment gap; "
              "calibrated omics contrast is small");
  if (log)
    for (const auto &block : k.pd_blocks)
      if (block.relative_norm_f >= .05)
        log->warn(block.block + " nearPD changed the jittered covariance by " +
                  std::to_string(100 * block.relative_norm_f) +
                  "% in Frobenius norm");
  if (mode == "B")
    write_file(dir / "b_calibration.tsv", [&](std::ostream &out) {
      auto &c = k.calibration;
      double gss = 0, final_k = 0;
      for (const auto &block : k.pd_blocks) {
        if (block.block == "Gss")
          gss = block.relative_norm_f;
        if (block.block == "K")
          final_k = block.relative_norm_f;
      }
      out << "method\tapplied\tg_all_mean\tg_diag_mean\to_all_mean\to_diag_"
             "mean\tslope\tshift_all_entries\tafter_all_mean\tafter_diag_"
             "mean\tpd_policy\tpd_action\tgss_relative_normF\tk_relative_"
             "normF\tnegative_slope\tprojection_ge_5pct\to_scaled_moment_gap"
             "\tg_scaled_moment_gap\till_conditioned_denominator\tnear_zero_"
             "genomic_contrast\n"
          << calibration_name(calibration) << '\t' << std::isfinite(c.s) << '\t'
          << c.g_mean << '\t' << c.g_diag << '\t' << c.o_mean << '\t'
          << c.o_diag << '\t' << c.s << '\t' << c.t << '\t' << c.after_mean
          << '\t' << c.after_diag << '\t' << policy_name(policy) << '\t'
          << field(k.correction) << '\t' << gss << '\t' << final_k << '\t'
          << (c.s < 0) << '\t' << (std::max(gss, final_k) >= .05) << '\t'
          << c.o_gap_scaled << '\t' << c.g_gap_scaled << '\t'
          << (c.o_gap_scaled <= caution) << '\t' << (c.g_gap_scaled <= caution)
          << '\n';
    });
  write_pd(dir, k, policy);
}
void write_cv_workspace(const fs::path &dir, const CVWorkspace &ws) {
  write_file(dir / "worker_memory.tsv", [&](std::ostream &f) {
    f << "shared_mib\tper_worker_mib\tworkers\testimated_mib\tmax_train\trhs_"
         "panel\tfeature_block_rows\n"
      << ws.shared_mib << '\t' << ws.per_worker_mib << '\t' << ws.workers
      << '\t' << ws.shared_mib + ws.workers * ws.per_worker_mib << '\t'
      << ws.training << '\t' << ws.panel << '\t' << ws.block << '\n';
  });
}
void write_search(const fs::path &dir, const Tuning &t, PdPolicy policy,
                  bool operator_backend, const Fusion &kernel,
                  const FitOptions &options, size_t selected,
                  const Ids &rejected, const std::vector<bool> &uncertified,
                  size_t failures, bool partial, double alpha, double beta) {
  const auto &result = t.search;
  const auto &trials = result.trials;
  const size_t count = trials.size();
  write_file(dir / "search.tsv", [&](std::ostream &trace) {
    trace << "stage\talpha\tbeta\tmean\tvalid\treason\tcorrection";
    for (const auto &column : t.fold_columns)
      trace << '\t' << column;
    trace
        << "\treference_best\tfull_status\tfull_reason\tpd_policy\tnearpd_"
           "blocks\tmax_relative_normF\tfull_nearpd_blocks\tfull_max_relative_"
           "normF\trequested_domain\tbackend\tcandidate_status\tsearch_"
           "coverage\tprobe_attempts\tretry_reserved_probes\tfolds_scored_last_"
           "attempt\tfold_attempts\tfolds_completed\tretry_used\tdiscarded_fit_"
           "probes\tfolds_unattempted\tfolds_failed_last_execution\tfolds_"
           "completed_last_execution\tlambda\teffective_A\teffective_"
           "G\teffective_O\teligible_for_selection\treview_attempted\n";
    for (size_t i = 0; i < count; ++i) {
      const auto &v = trials[i];
      const auto &e = v.result;
      trace << v.stage << '\t' << v.alpha << '\t' << v.beta << '\t' << e.value
            << '\t' << e.reason.empty() << '\t' << field(e.reason) << '\t'
            << e.correction;
      for (auto score : e.scores)
        trace << '\t' << score;
      const bool ref_best =
          std::isfinite(result.best) && v.alpha == result.alpha &&
          v.beta == result.beta &&
          (!std::isfinite(v.lambda) || v.lambda == result.best_lambda);
      const char *status = i == selected          ? "selected"
                           : !rejected[i].empty() ? "rejected"
                                                  : "not_checked";
      trace << '\t' << ref_best << '\t' << status << '\t' << field(rejected[i])
            << '\t' << policy_name(policy) << '\t' << e.nearpd_blocks << '\t'
            << e.max_relative_norm_f;
      if (i == selected) {
        size_t projected = 0;
        double relative = 0;
        for (const auto &block : kernel.pd_blocks) {
          projected += block.projected;
          relative = std::max(relative, block.relative_norm_f);
        }
        trace << '\t' << projected << '\t' << relative;
      } else
        trace << "\tNA\tNA";
      trace << '\t' << t.domain << '\t'
            << (operator_backend ? "operator" : "dense") << '\t'
            << (uncertified[i] ? "uncertified" : e.outcome) << '\t'
            << (partial ? "partial" : "complete") << '\t' << field(e.attempts)
            << '\t' << e.retry_spent << '\t'
            << std::count_if(e.scores.begin(), e.scores.end(),
                             [](double x) { return std::isfinite(x); })
            << '\t' << e.fold_attempts << '\t' << e.successful_fold_fits << '\t'
            << e.retry_used << '\t' << e.discarded_probes << '\t'
            << t.scorable - std::count_if(e.fold_state.begin(),
                                          e.fold_state.end(),
                                          [](int s) { return s != 0; })
            << '\t' << std::count(e.fold_state.begin(), e.fold_state.end(), 1)
            << '\t' << std::count(e.fold_state.begin(), e.fold_state.end(), 2);
      bool b_mode = t.availability == "mask-validation-omics" || t.mode == "B";
      trace << '\t' << (std::isfinite(v.lambda) ? v.lambda : options.lambda)
            << '\t' << (b_mode ? 1 - v.beta : 1 - v.alpha - v.beta) << '\t'
            << (b_mode ? (1 - v.alpha) * v.beta : v.beta) << '\t'
            << (b_mode ? v.alpha * v.beta : v.alpha) << '\t' << v.selectable
            << '\t' << v.reviewed << '\n';
    }
  });
  size_t scored = 0, completed = 0, probe_failed = 0, numerical = 0,
         invalid = 0, unavailable = 0, spent = 0, attempted = 0,
         physical_completed = 0, used = 0, discarded = 0;
  for (const auto &v : trials) {
    const auto &e = v.result;
    scored += e.reason.empty() && std::isfinite(e.value);
    completed += std::count_if(e.scores.begin(), e.scores.end(),
                               [](double s) { return std::isfinite(s); });
    bool exhausted = e.probe_exhausted;
    probe_failed += exhausted;
    numerical += e.outcome == "fit_failed" && !exhausted;
    invalid += e.outcome == "invalid";
    unavailable += e.outcome == "uncertified";
    spent += e.retry_spent;
    used += e.retry_used;
    discarded += e.discarded_probes;
    attempted += e.fold_attempts;
    physical_completed += e.successful_fold_fits;
  }
  size_t undefined = std::count_if(trials.begin(), trials.end(), [](auto &v) {
    return v.result.outcome == "undefined_metric";
  });
  const auto pair =
      paired_score(result, selected, t.scorable, t.rule, rejected);
  if (pair.folds)
    write_paired_scores(dir, result, selected, pair, t.fold_columns,
                        options.seed);
  const size_t eligible =
      std::count_if(trials.begin(), trials.end(), [&](const Trial &v) {
        return v.selectable && fully_scored(v.result, t.scorable);
      });
  const size_t unresolved =
      std::count_if(trials.begin(), trials.end(), [&](const Trial &v) {
        return !v.selectable || !fully_scored(v.result, t.scorable);
      });
  write_file(dir / "tuning.tsv", [&](std::ostream &f) {
    f << "metric\tselection_score\tstop\tcoverage\treference_best_alpha"
         "\treference_best_beta\treference_best_score\tselected_"
         "alpha\tselected_beta"
         "\tfull_rejections\trequested_domain\tbackend\tsearch_coverage\tscore_"
         "policy\tscore_scale\tcomparison_tie\tcomparison_stop\tpd_"
         "coverage\tcandidates_visited\tcandidates_scored\tscorable_folds_per_"
         "point\tfolds_completed\tprobe_exhausted\tnumerical_failures\tinvalid_"
         "kernel\tuncertified\tretry_budget\tretry_reserved\tfolds_scored_last_"
         "attempt\tfold_attempts\tfull_invalid\tfull_uncertified\tvalidation_"
         "unscorable\tsearch_policy\tretry_policy\tretry_used\tretry_"
         "unused\tdiscarded_fit_probes\tundefined_metric\tscore_"
         "prediction\tscore_col\tscored_records_per_point\tomics_"
         "availability\tb_calibration\tselected_lambda\tselected_G_"
         "only\tdomain_certification\tcandidates_fully_scored\tfit_"
         "failed\tunresolved_challengers\tselected_score\tbest_competing_"
         "score\tpaired_difference\tcomparison_status\tpaired_max_abs_fold_"
         "difference\tapproved_scoring_points\trefine_budget\n"
      << t.metric << '\t'
      << (selected < count ? trials[selected].result.value : NAN) << '\t'
      << result.stop << '\t' << field(t.coverage) << '\t' << result.alpha
      << '\t' << result.beta << '\t' << result.best << '\t'
      << (selected < count ? alpha : NAN) << '\t'
      << (selected < count ? beta : NAN) << '\t' << failures << '\t' << t.domain
      << '\t' << (operator_backend ? "operator" : "dense") << '\t'
      << (!count ? "not_checked" : (partial ? "partial" : "complete")) << '\t'
      << t.score_policy << '\t' << t.rule.scale << "\t1e-12\t1e-4\t"
      << (!count ? "not_checked" : (partial ? "partial" : "complete")) << '\t'
      << count << '\t' << scored << '\t' << t.scorable << '\t'
      << physical_completed << '\t' << probe_failed << '\t' << numerical << '\t'
      << invalid << '\t' << unavailable << '\t' << t.budget << '\t' << spent
      << '\t' << completed << '\t' << attempted << '\t'
      << failures - std::count(uncertified.begin(), uncertified.end(), true)
      << '\t' << std::count(uncertified.begin(), uncertified.end(), true)
      << '\t' << t.fold_columns.size() - t.scorable << '\t' << t.search_policy
      << '\t' << t.retry_policy << '\t' << used << '\t' << spent - used << '\t'
      << discarded << '\t' << undefined << '\t'
      << (options.score_yhat ? "yhat" : "u") << '\t' << field(t.truth_column)
      << '\t' << t.score_records << '\t' << t.availability << '\t'
      << calibration_name(t.calibration) << '\t'
      << (selected < count && options.varcomp == "fixed" ? options.lambda : NAN)
      << '\t' << (selected < count && alpha == 0 && beta == 1) << '\t'
      << (!count ? "not_checked" : (partial ? "partial" : "visited_only"))
      << '\t' << (t.screened ? eligible : scored) << '\t' << numerical << '\t'
      << unresolved << '\t'
      << (selected < count ? trials[selected].result.value : NAN) << '\t'
      << pair.competitor << '\t' << pair.difference << '\t'
      << (unresolved ? "partial:" : "") << pair.status << '\t'
      << pair.max_fold_difference << '\t' << eligible << '\t' << t.review_budget
      << '\n';
  });
}
} // namespace fsb
