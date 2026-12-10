# Build the collected diagnostic profile tables and plot from RED results.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
root <- args[[1L]]
options(digits = 17)
read_rows <- function(path) read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
write_rows <- function(table, file) {
  write.table(table, file.path(root, file), sep = "\t", row.names = FALSE, quote = FALSE, na = "")
}

verified_pairs <- function(rows) {
  tolerance <- pmax(2e-5, pmin(2e-4, abs(rows$observed_delta) * 0.01))
  rows$status == "Verified pair" & rows$nested & is.finite(rows$delta) &
    is.finite(rows$restricted_gap) & is.finite(rows$unrestricted_gap) &
    rows$restricted_gap <= tolerance & rows$unrestricted_gap <= tolerance
}

tail_bounds <- function(rows, observed, count, flagged = integer()) {
  in_look <- rows$replicate <= count
  good <- in_look & verified_pairs(rows) & !rows$replicate %in% flagged
  returned <- sum(in_look)
  exceed <- sum(good & rows$delta >= observed)
  unresolved <- count - sum(good)
  extreme <- exceed + unresolved
  error <- 0.05 / (2 * 3)
  c(nested_agreeing = sum(good), exceedances = exceed, unresolved = unresolved,
    tail_lower = (1 + exceed) / (count + 1), tail_upper = (1 + extreme) / (count + 1),
    mc_lower = if (exceed > 0) qbeta(error, exceed, count - exceed + 1) else 0,
    mc_upper = if (extreme < count) qbeta(1 - error, extreme + 1, count - extreme) else 1,
    returned = returned, missing_receipts = count - returned, numerically_unresolved = returned - sum(good))
}

baseline_folder <- file.path(root, "baseline")
joint <- rev(sort(list.files(baseline_folder, pattern = "^reference_joint_recheck(_[0-9]{2})?$",
                             full.names = TRUE)))
folder <- if (length(joint)) joint[[1L]] else NULL
joint_suffix <- if (length(joint)) sub("^reference_joint_recheck", "", basename(folder)) else ""
updated_q <- if (length(joint)) read_rows(file.path(folder, "receipt.tsv"))$best_q else NA_real_
reference_paths <- file.path(baseline_folder, c("reference_refined.tsv", "reference.tsv"))
if (length(joint)) reference_paths <- c(file.path(folder, "reference.tsv"), reference_paths)
reference_path <- reference_paths[which(file.exists(reference_paths))[[1L]]]
reference <- read_rows(reference_path)
registry <- read_rows(file.path(root, "preflight", "bounds.tsv"))
targets <- reference$parameter[seq_len(14L)]
face_paths <- list.files(file.path(baseline_folder, paste0("domain_face_checks", joint_suffix)),
                         pattern = "^receipt\\.tsv$", recursive = TRUE, full.names = TRUE)
checked_faces <- do.call(rbind, lapply(face_paths, function(path) {
  read_rows(path)[c("parameter", "side", "value", "reference_q", "equivalent")]
}))
verified_face <- function(parameter, side) {
  if (is.null(checked_faces)) return(numeric())
  match <- checked_faces$parameter == parameter & checked_faces$side == side &
    checked_faces$equivalent & abs(checked_faces$reference_q - updated_q) <= 1e-9
  checked_faces$value[match]
}
observed_dirs <- file.path(root, c("observed_gradient_checks", "observed_gradient_followup",
                                  "observed_gradient_followup2", "observed_gradient_followup3",
                                  "observed_gradient_followup4", "observed_gradient_followup5"))
observed <- unlist(lapply(observed_dirs, list.files, pattern = "^receipt\\.tsv$",
                          recursive = TRUE, full.names = TRUE), use.names = FALSE)
if (length(observed)) {
  checks <- do.call(rbind, lapply(observed, function(path) {
    row <- read_rows(path)
    row$stage <- basename(dirname(dirname(dirname(path))))
    row$comparison_q <- if (is.finite(updated_q)) updated_q else row$baseline_q
    row$delta_q <- row$best_q - row$comparison_q
    row$tolerance <- max(2e-5, min(2e-4, abs(row$delta_q) * 0.01))
    row$agreement_passed <- row$delta_q >= -1e-9 && row$agreement <= row$tolerance
    row
  }))
  write_rows(checks[order(checks$value, checks$stage), ], "observed_candidate_checks.tsv")
}
check_folders <- list.files(root, pattern = "^observed_joint_recheck(_[0-9]{2})?$", full.names = TRUE)
joint_checks <- list.files(check_folders, pattern = "^receipt\\.tsv$", recursive = TRUE, full.names = TRUE)
comparisons <- NULL
restricted_evidence <- NULL
fields <- c("group", "point", "scenario", "best_q", "agreement")
if (length(joint_checks)) {
  all_checks <- do.call(rbind, lapply(joint_checks, read_rows))
  all_checks$delta_q <- all_checks$best_q - all_checks$baseline_q
  all_checks$material_improvement <- all_checks$difference > all_checks$tolerance
  write_rows(all_checks[order(all_checks$baseline_q, all_checks$group, all_checks$point), ],
             "observed_joint_recheck_summary.tsv")
  comparisons <- all_checks[abs(all_checks$baseline_q - updated_q) <= 1e-9, ]
  restricted_evidence <- all_checks[fields]
}
polish_folders <- list.files(root, pattern = "^observed_joint_polish(_[0-9]{2})?(_retry)?$",
                           full.names = TRUE)
polish_paths <- list.files(polish_folders, pattern = "^receipt\\.tsv$", recursive = TRUE, full.names = TRUE)
polished <- do.call(rbind, lapply(polish_paths, function(path) {
  row <- read_rows(path)
  row$scenario <- basename(dirname(path))
  row[fields]
}))
restricted_evidence <- rbind(restricted_evidence, polished)
joint_audits <- lapply(c("bootstrap", "bootstrap_bank_review", "coverage"), function(role) {
  folder_name <- paste0(role, "_joint_audit")
  folders <- list.files(root, pattern = paste0("^", folder_name, "(_[0-9]{2})?$"), full.names = TRUE)
  paths <- list.files(folders, pattern = "^receipt\\.tsv$", recursive = TRUE, full.names = TRUE)
  do.call(rbind, lapply(paths, function(path) {
    row <- read_rows(path)
    group_path <- dirname(dirname(dirname(dirname(path))))
    row$group <- basename(group_path)
    row$role <- role
    row$joint_suffix <- sub(paste0("^", folder_name), "", basename(dirname(group_path)))
    row
  }))
})
all_audits <- do.call(rbind, joint_audits)
audits <- NULL
if (!is.null(all_audits)) {
  write_rows(all_audits[order(all_audits$joint_suffix, all_audits$role, all_audits$group,
                            all_audits$point, all_audits$replicate), ],
             "joint_reference_pair_checks.tsv")
  audits <- all_audits[all_audits$joint_suffix == joint_suffix, ]
}
improved_replicates <- function(rows, role, count) {
  if (is.null(audits)) return(integer())
  found <- audits$role == role & audits$group == rows$group[[1L]] &
    audits$point == rows$point[[1L]] & audits$scenario == rows$scenario[[1L]] &
    audits$replicate <= count & audits$new_start_improved
  audits$replicate[found]
}
profiles <- file.path(root, c("pilot", "remaining", "limits_beta_lower", "limits_pilot_near", "limits_beta_upper",
                              "limits_smax_lower", "limits_pmisseg_lower"),
                      "profile.tsv")
profiles <- profiles[file.exists(profiles)]
if (length(profiles)) {
  points <- do.call(rbind, lapply(profiles, function(path) {
    points <- read_rows(path)
    points$group <- basename(dirname(path))
    points
  }))
  if (is.finite(updated_q)) points$delta_q <- points$Q - updated_q
  points <- points[order(match(points$target, targets), points$coordinate), ]
  write_rows(points, "profile_points.tsv")
  vectors <- lapply(which(is.finite(points$Q)), function(i) {
    row <- points[i, ]
    path <- file.path(root, row$group, row$source,
                      sprintf("point_%03d", row$point), "vector.tsv")
    values <- read_rows(path)
    stopifnot(identical(values$parameter, reference$parameter),
              abs(values$value[match(row$target, values$parameter)] - row$value) <=
                1e-13 * max(1, abs(row$value)))
    data.frame(target = row$target, fixed_value = row$value, Q = row$Q, values)
  })
  if (length(vectors)) write_rows(do.call(rbind, vectors), "refitted_vectors.tsv")
  endpoints <- do.call(rbind, lapply(targets, function(target) {
    rows <- points[points$target == target, ]
    center <- reference[reference$parameter == target, ]
    do.call(rbind, lapply(c("Lower", "Upper"), function(side) {
      direction <- if (side == "Lower") rows$value < center$value else rows$value > center$value
      section <- rows[direction, ]
      valid <- section[is.finite(section$delta_q), ]
      on_boundary <- length(verified_face(target, side)) > 0L ||
        center$normalized == if (side == "Lower") 0 else 1
      endpoint_status <- if (!nrow(rows)) "Profile pending" else
        if (on_boundary) "Reference on original domain boundary" else "95% endpoint not calibrated"
      data.frame(parameter = target, side = side, reference = center$value,
                 points = nrow(section), replayed = nrow(valid),
                 farthest_replayed = if (nrow(valid)) {
                   if (side == "Lower") min(valid$value) else max(valid$value)
                 } else NA_real_,
                 maximum_delta_q = if (nrow(valid)) max(valid$delta_q) else NA_real_,
                 endpoint_status = endpoint_status)
    }))
  }))
  write_rows(endpoints, "endpoint_status.tsv")

  grDevices::png(file.path(root, "mechanism_profiles.png"), width = 2280, height = 1800, res = 180)
  graphics::par(mfrow = c(4L, 4L), mar = c(3.0, 3.7, 2.1, 0.6), oma = c(2.4, 0.8, 3.2, 0.6))
  for (target in targets) {
    rows <- points[points$target == target, ]
    center <- reference[reference$parameter == target, ]
    valid <- is.finite(rows$delta_q)
    if (!any(valid)) {
      plot.new()
      title(target)
      text(0.5, 0.5, "Awaiting verified points")
      next
    }
    log_axis <- startsWith(registry$transformed[match(target, registry$parameter)], "log10_")
    plot(rows$value, rows$delta_q, log = if (log_axis) "x" else "",
         xlim = range(rows$value, center$value, finite = TRUE),
         ylim = range(c(0, rows$delta_q[valid])), type = "n",
         xlab = "", ylab = expression(Delta * Q), main = target)
    abline(h = 0, v = center$value, col = "grey75", lty = 2)
    symbols <- ifelse(rows$observation_switches > 0 | rows$propagation_switches > 0, 17, 19)
    points(rows$value[valid], rows$delta_q[valid], pch = symbols[valid], col = "#165273", cex = 0.8)
    if (any(!valid)) rug(rows$value[!valid], col = "#A5532B", lwd = 1.5)
  }
  mtext("Seed144 production objective profiles", outer = TRUE, line = 1.1,
        cex = 1.2, font = 2)
  mtext("Triangles mark passage-day changes from the reference used for the original grid. Orange ticks mark unresolved points.",
        side = 1, outer = TRUE, line = 0.5, cex = 0.72)
  dev.off()
}

available_receipts <- function(role) {
  folders <- file.path(root, paste0(role, c("", "_recovery", "_branch", "_gradient",
                                          "_gradient_retry", "_gradient_retry2", "_gradient_retry3",
                                          "_gradient_retry4", "_gradient_retry5", "_gradient_retry6",
                                          "_gradient_retry7", "_gradient_retry8")))
  files <- sort(unique(unlist(lapply(folders, list.files, pattern = "^receipt\\.tsv$", recursive = TRUE))))
  vapply(files, function(file) {
    paths <- file.path(folders, file)
    paths <- paths[file.exists(paths)]
    rows <- lapply(paths, read_rows)
    same <- c("point", "replicate", "scenario")
    stopifnot(all(vapply(rows, function(row) identical(row[same], rows[[1L]][same]), TRUE)))
    seeds <- unlist(lapply(rows, function(row) row$seed), use.names = FALSE)
    stopifnot(length(unique(seeds[!is.na(seeds)])) <= 1L)
    verified <- vapply(rows, function(row) row$status == "Verified pair", TRUE)
    paths[[if (any(verified)) which(verified)[[1L]] else 1L]]
  }, "")
}

read_receipts <- function(paths) {
  paired_rows <- lapply(paths, function(path) {
    row <- read_rows(path)
    row$group <- basename(dirname(dirname(dirname(dirname(path)))))
    row
  })
  fields <- unique(unlist(lapply(paired_rows, names)))
  do.call(rbind, lapply(paired_rows, function(row) {
    row[setdiff(fields, names(row))] <- NA
    row[fields]
  }))
}

point_key <- function(rows) paste(rows$group, rows$point, rows$scenario, sep = "/")

receipts <- available_receipts("bootstrap")
if (length(receipts)) {
  count_pairs <- read_receipts(receipts)
  write_rows(count_pairs, "bootstrap_pair_receipts.tsv")
  summary <- do.call(rbind, lapply(split(count_pairs, list(count_pairs$group, count_pairs$point,
                                                        count_pairs$scenario), drop = TRUE), function(rows) {
    usable <- rows$nested & is.finite(rows$delta)
    data.frame(group = rows$group[1], point = rows$point[1], scenario = rows$scenario[1],
               returned = nrow(rows), nested = sum(usable), pairs_with_both_start_gaps_at_most_0_0002 =
                 sum(usable & rows$restricted_gap <= 0.0002 & rows$unrestricted_gap <= 0.0002),
               median_seconds = median(rows$elapsed_seconds), total_calls = sum(rows$calls),
               min_delta_q = if (any(usable)) min(rows$delta[usable]) else NA_real_,
               max_delta_q = if (any(usable)) max(rows$delta[usable]) else NA_real_)
  }))
  write_rows(summary, "bootstrap_summary.tsv")
  solver_review_plans <- list.files(file.path(root, "plans"),
                                    pattern = "_shared_start_bank_review[.]tsv$", full.names = TRUE)
  review_keys <- unique(unlist(lapply(solver_review_plans, function(path) {
    point_key(read_rows(path))
  }), use.names = FALSE))
  candidates <- count_pairs[count_pairs$group != "baseline", ]
  formal <- split(candidates, point_key(candidates))
  review_receipts <- available_receipts("bootstrap_bank_review")
  complete_shared <- list()
  if (length(review_receipts)) {
    shared_pairs <- read_receipts(review_receipts)
    write_rows(shared_pairs, "bootstrap_shared_start_pair_receipts.tsv")
    shared <- split(shared_pairs, point_key(shared_pairs))
    for (key in intersect(review_keys, names(shared))) {
      rows <- shared[[key]][order(shared[[key]]$replicate), ]
      # Keep the targeted review out of the tail counts until every draw used the common rule.
      if (!identical(rows$replicate, seq_len(799L))) next
      original <- formal[[key]]
      index <- match(rows$replicate, original$replicate)
      stopifnot(!anyNA(index), identical(rows$seed, original$seed[index]),
                identical(rows$observed_delta, original$observed_delta[index]))
      complete_shared[[key]] <- rows
    }
    formal[names(complete_shared)] <- complete_shared
  }
  if (length(formal)) {
    tails <- do.call(rbind, lapply(formal, function(rows) {
      looks <- c(199L, 399L, 799L)
      registered <- looks[looks <= max(rows$replicate)]
      if (!length(registered)) return(NULL)
      stopifnot(!anyDuplicated(rows$replicate), length(unique(rows$observed_delta)) == 1L)
      frozen_delta <- rows$observed_delta[[1L]]
      delta <- frozen_delta
      generator_status <- "Frozen observed fit"
      anchor_path <- file.path(root, "anchors", rows$group[[1L]], sprintf("point_%03d", rows$point[[1L]]),
                               rows$scenario[[1L]], "anchor.tsv")
      if (file.exists(anchor_path)) {
        anchor <- read_rows(anchor_path)
        stopifnot(abs(anchor$delta_q - delta) <= 1e-12)
        if (is.finite(updated_q) && abs(updated_q - anchor$baseline_q) > 1e-9) {
          delta <- anchor$Q - updated_q
          generator_status <- "Observed refit needs new reference check"
          revised <- if (is.null(comparisons)) data.frame() else
            comparisons[comparisons$group == rows$group[[1L]] &
                          comparisons$point == rows$point[[1L]] &
                          comparisons$scenario == rows$scenario[[1L]], ]
          history <- if (is.null(restricted_evidence)) data.frame() else
            restricted_evidence[restricted_evidence$group == rows$group[[1L]] &
                                  restricted_evidence$point == rows$point[[1L]] &
                                  restricted_evidence$scenario == rows$scenario[[1L]], ]
          if (nrow(history)) {
            best <- min(anchor$Q, history$best_q)
            delta <- best - updated_q
            tolerance <- max(2e-5, min(2e-4, abs(delta) * 0.01))
            frozen_verified <- anchor$observed_fit_status == "Verified and polished before freezing"
            generator_status <- if (delta < -1e-9) "Constrained fit improves joint reference" else
              if (anchor$Q - best > tolerance) "Observed generator needs recalibration" else
              if (!nrow(revised)) "Observed refit needs new reference check" else
              if (!frozen_verified && all(history$agreement > tolerance)) "Observed refit agreement unresolved" else
                "Rechecked against joint reference"
          }
        } else if (length(profiles)) {
          q <- min(points$Q - points$delta_q, na.rm = TRUE)
          if (is.finite(q)) delta <- anchor$Q - q
        }
      }
      fit_role <- if (point_key(rows[1L, ]) %in% names(complete_shared)) "bootstrap_bank_review" else "bootstrap"
      pair_audits <- if (is.null(audits)) data.frame() else
        audits[audits$role == fit_role & audits$group == rows$group[[1L]] &
                 audits$point == rows$point[[1L]] & audits$scenario == rows$scenario[[1L]], ]
      do.call(rbind, lapply(registered, function(count) {
        checked <- which(pair_audits$replicate <= count)
        improved <- improved_replicates(rows, fit_role, count)
        bounds <- tail_bounds(rows, delta, count, flagged = improved)
        decision <- if (max(bounds[c("tail_upper", "mc_upper")]) < 0.05) {
          "Excluded under working generator"
        } else if (min(bounds[c("tail_lower", "mc_lower")]) > 0.05) {
          "Retained under working generator"
        } else "Inconclusive"
        data.frame(group = rows$group[[1L]], point = rows$point[[1L]],
                   scenario = rows$scenario[[1L]], pairs = count,
                   observed_delta = delta, t(bounds), decision = decision,
                   frozen_observed_delta = frozen_delta, generator_status = generator_status,
                   joint_pairs_checked = length(checked), joint_pairs_flagged = length(improved))
      }))
    }))
    if (!is.null(tails)) {
      calibrated_with_shared <- point_key(tails) %in% names(complete_shared)
      under_review <- point_key(tails) %in% review_keys & !calibrated_with_shared
      tails$fit_protocol <- ifelse(calibrated_with_shared, "Shared start bank", "Original start selection")
      fixed_starts <- file.exists(file.path(root, "anchors", tails$group,
                                            sprintf("point_%03d", tails$point), tails$scenario,
                                            "fixed_starts.tsv"))
      tails$fit_protocol[fixed_starts] <- "Frozen start bank"
      tails$solver_review <- ifelse(under_review, "Starting-point review pending", "")
      write_rows(tails, "bootstrap_point_decisions.tsv")
      bridge_scenarios <- c("count_bridge", "count_bridge_v2", "count_bridge_v3")
      latest <- tails[tails$scenario %in% bridge_scenarios, ]
      latest <- latest[order(match(latest$scenario, bridge_scenarios), latest$pairs, decreasing = TRUE), ]
      latest <- latest[!duplicated(latest[c("group", "point")]), ]
      latest$decision[nzchar(latest$solver_review)] <- "Inconclusive"
      tests <- merge(points, latest, by = c("group", "point"))
      limits <- lapply(targets, function(target) {
        center <- reference[reference$parameter == target, ]
        tests_for_target <- tests[tests$target == target, ]
        lapply(c(-1, 1), function(direction) {
          side_name <- if (direction < 0) "Lower" else "Upper"
          face <- verified_face(target, side_name)
          signed_distance <- (tests_for_target$coordinate - center$normalized) * direction
          side <- tests_for_target[signed_distance > 1e-12, ]
          distance <- signed_distance[signed_distance > 1e-12]
          side <- side[order(distance), ]
          side$distance <- sort(distance)
          verified_generators <- c("Frozen observed fit", "Rechecked against joint reference")
          qualified <- side[side$generator_status %in% verified_generators &
                            side$decision != "Inconclusive", ]
          retained_sequence <- c(TRUE, qualified$decision == "Retained under working generator")
          coordinates <- c(center$normalized, qualified$coordinate)
          values <- c(center$value, qualified$value)
          crossing <- which(head(retained_sequence, -1L) != tail(retained_sequence, -1L))
          crossing_width <- abs(coordinates[crossing + 1L] - coordinates[crossing])
          precise <- crossing_width <= 0.005 + 1e-12
          crossings <- data.frame(parameter = rep(target, length(crossing)),
                                  side = rep(side_name, length(crossing)),
                                  transition = ifelse(retained_sequence[crossing],
                                                      "Exit from retained set", "Re-entry into retained set"),
                                  inward_value = values[crossing], outward_value = values[crossing + 1L],
                                  normalized_width = crossing_width, precision_met = precise)
          review_values <- side$value[nzchar(side$solver_review)]
          retained <- qualified[qualified$decision == "Retained under working generator", ]
          excluded <- qualified[qualified$decision == "Excluded under working generator", ]
          inside <- NA_real_
          outside <- NA_real_
          width <- NA_real_
          later_retained <- ""
          status <- "Unresolved"
          if (length(face) || (direction < 0 && center$normalized == 0) ||
              (direction > 0 && center$normalized == 1)) {
            inside <- if (length(face)) face[[1L]] else center$value
            status <- "Reference on original domain boundary"
          } else if (nrow(excluded)) {
            outside <- excluded$value[[1L]]
            cross <- excluded$distance[[1L]]
            inward <- retained[retained$distance < cross, ]
            inside <- if (nrow(inward)) tail(inward$value, 1L) else center$value
            width <- cross - if (nrow(inward)) tail(inward$distance, 1L) else 0
            reentry <- retained$value[retained$distance > cross]
            later_retained <- paste(format(reentry, digits = 12), collapse = ",")
            domain_coordinate <- if (direction < 0) 0 else 1
            final_crossing_bracketed <- length(crossing) && all(precise) &&
              (!tail(retained_sequence, 1L) || tail(coordinates, 1L) == domain_coordinate)
            status <- if (length(reentry)) {
              if (final_crossing_bracketed) "Pointwise bootstrap crossings bracketed" else
                "Retained point beyond first exclusion"
            } else if (width <= 0.005 + 1e-12) "Pointwise bootstrap bracket" else "Bracket requires refinement"
          } else if (nrow(retained)) {
            inside <- tail(retained$value, 1L)
            edge <- tail(retained, 1L)
            domain_face <- if (direction < 0) 0 else 1
            if (edge$coordinate == domain_face) {
              status <- "Original domain boundary retained"
            }
          }
          if (status == "Unresolved" && any(side$decision != "Inconclusive" &
                                           !side$generator_status %in% verified_generators)) {
            status <- "Endpoint bracket needs observed fit recheck"
          }
          list(endpoint = data.frame(parameter = target, side = side_name,
                                    reference = center$value, retained_value = inside, excluded_value = outside,
                                    normalized_width = width, calibrated_points = nrow(side),
                                    later_retained = later_retained, status = status,
                                    points_under_solver_review = paste(format(review_values, digits = 12), collapse = ",")),
               crossings = crossings)
        })
      })
      directions <- unlist(limits, recursive = FALSE)
      limit_table <- do.call(rbind, lapply(directions, `[[`, "endpoint"))
      write_rows(limit_table, "conditional_endpoint_evidence.tsv")
      write_rows(do.call(rbind, lapply(directions, `[[`, "crossings")), "conditional_crossing_evidence.tsv")
      stopifnot(identical(endpoints[c("parameter", "side")], limit_table[c("parameter", "side")]))
      endpoints$conditional_retained <- limit_table$retained_value
      endpoints$conditional_excluded <- limit_table$excluded_value
      endpoints$normalized_bracket_width <- limit_table$normalized_width
      has_decision <- limit_table$status != "Unresolved" &
        limit_table$status != "Reference on original domain boundary"
      endpoints$endpoint_status[has_decision] <- limit_table$status[has_decision]
      write_rows(endpoints, "endpoint_status.tsv")
    }
  }
}

coverage_receipts <- available_receipts("coverage")
if (length(receipts) && length(coverage_receipts)) {
  coverage <- read_receipts(coverage_receipts)
  outcomes <- lapply(split(coverage, list(coverage$group, coverage$point,
                                         coverage$scenario), drop = TRUE), function(rows) {
    total <- 199L
    stopifnot(!anyDuplicated(rows$replicate), all(rows$replicate %in% seq_len(total)))
    used <- count_pairs$group == rows$group[[1L]] &
            count_pairs$point == rows$point[[1L]] & count_pairs$scenario == rows$scenario[[1L]]
    key <- point_key(rows[1L, ])
    fits <- if (key %in% names(complete_shared)) complete_shared[[key]] else count_pairs[used, ]
    fit_role <- if (key %in% names(complete_shared)) "bootstrap_bank_review" else "bootstrap"
    looks <- c(199L, 399L, 799L)
    looks <- looks[looks <= max(c(0L, fits$replicate))]
    if (!length(looks)) return(NULL)
    count <- max(looks)
    good <- fits$replicate <= count & verified_pairs(fits) &
      !fits$replicate %in% improved_replicates(rows, fit_role, count)
    reference <- sort(fits$delta[good])
    missing <- count - length(reference)
    rank <- ceiling(0.95 * (count + 1L))
    cut_lower <- if (rank <= missing) -Inf else reference[[rank - missing]]
    cut_upper <- if (rank > length(reference)) Inf else reference[[rank]]
    checked <- verified_pairs(rows) & !rows$replicate %in% improved_replicates(rows, "coverage", total)
    retained_lower <- sum(checked & rows$delta <= cut_lower)
    retained_upper <- sum(checked & rows$delta <= cut_upper) + total - sum(checked)
    data.frame(group = rows$group[[1L]], point = rows$point[[1L]],
               scenario = rows$scenario[[1L]], calibration_replicates = count,
               cutoff_lower = cut_lower, cutoff_upper = cut_upper,
               independent_returned = nrow(rows), independent_planned = total,
               independent_verified = sum(checked),
               coverage_lower = retained_lower / total, coverage_upper = retained_upper / total,
               coverage_mc_lower = if (retained_lower > 0) {
                 qbeta(0.025, retained_lower, total - retained_lower + 1L)
               } else 0,
               coverage_mc_upper = if (retained_upper < total) {
                 qbeta(0.975, retained_upper + 1L, total - retained_upper)
               } else 1)
  })
  outcomes <- do.call(rbind, outcomes)
  if (!is.null(outcomes)) write_rows(outcomes, "working_generator_coverage.tsv")
}
