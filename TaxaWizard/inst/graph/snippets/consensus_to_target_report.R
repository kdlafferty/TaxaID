# Edge: consensus + posteriors -> target_report
# Source: TaxaAssign::summarize_target_detections()
#
# One answer per listed target taxon per group (composite or field sample):
# detected in k of n replicates, supported only at a coarser rank, evaluated
# with nothing found, or not evaluable with the reason. Calls not on the list
# follow as off-target rows (in_target_list = FALSE), each at the rank it
# reached. Written for a bait design (hybridization capture: the taxa the bait
# set was designed for), and usable with any target list and any data type.
#
# The target list and the off-target flag are reporting only. They never enter
# a likelihood, a prior, a posterior or a call: the step reads the consensus
# and joins it to the detections.
#
# detections: one row per observation x replicate with observation_id,
#   group_id, replicate_id and count. For capture data, join
#   capture_detections (contigs_to_seq) to the observation ids by sequence;
#   the replicate is the library and the group is the composite or sample.
# replicate_kind: "technical" (aliquots of one extract or composite) or
#   "field" (independent samples). With technical replicates k of n measures
#   repeatability, not occupancy, and cross-talk among libraries from one
#   composite cannot be seen without blanks on the run.
# targets: data frame with taxon_name and optionally rank (and a kingdom or
#   other rank column to separate homonyms); NULL lists off-target calls only.
# coverage: the marker's TaxaLikely::audit_barcode_coverage() result, or NULL
#   (zero rows then read evaluated_0_reference_unknown unless a referenced
#   candidate inside the target is in the posteriors).
# hop_flags: TaxaFlag::flag_hopped_detections() output for the same
#   detections, or NULL (k_after_hop_removal is then NA).

target_report <- TaxaAssign::summarize_target_detections(
  {{consensus_var}},
  {{detections}},
  posterior_df   = {{posterior_var}},
  replicate_kind = {{replicate_kind}},
  targets        = {{targets}},
  coverage       = {{coverage}},
  hop_flags      = {{hop_flags}}
)
print(attr(target_report, "notes"))
print(attr(target_report, "conservation"))
