//! The `@{...}` JSON header line of the computeMatrix matrix file.

use crate::covcalc::Scalingregions;
use itertools::Itertools;

pub fn header_matrix(
    scale_regions: &Scalingregions,
    region_counts: &[u32],
    sortregions: &str,
    sortusing: &str,
) -> String {
    // Create the header for the matrix.
    // This is quite ugly, but this is mainly because we need to accomodate delta bwfiles.
    let mut headstr = String::new();
    headstr.push_str("@{");
    headstr.push_str(&format!(
        "\"upstream\":[{}],",
        (0..scale_regions.bwfiles)
            .map(|_| scale_regions.upstream)
            .collect::<Vec<_>>()
            .into_iter()
            .join(",")
    ));
    headstr.push_str(&format!(
        "\"downstream\":[{}],",
        (0..scale_regions.bwfiles)
            .map(|_| scale_regions.downstream)
            .collect::<Vec<_>>()
            .into_iter()
            .join(",")
    ));
    headstr.push_str(&format!(
        "\"body\":[{}],",
        (0..scale_regions.bwfiles)
            .map(|_| scale_regions.regionbodylength)
            .collect::<Vec<_>>()
            .into_iter()
            .join(",")
    ));
    headstr.push_str(&format!(
        "\"bin size\":[{}],",
        (0..scale_regions.bwfiles)
            .map(|_| scale_regions.binsize)
            .collect::<Vec<_>>()
            .into_iter()
            .join(",")
    ));
    // ref point can be empty (for scale_regions, for example).
    // To keep compatibility with deepTools 3 it should be written as null
    let refpointstring = (0..scale_regions.bwfiles)
        .map(|_| {
            if scale_regions.referencepoint.is_empty() {
                "null".to_string()
            } else {
                format!("\"{}\"", scale_regions.referencepoint)
            }
        })
        .join(",");
    headstr.push_str(&format!("\"ref point\":[{}],", refpointstring));

    headstr.push_str(&format!("\"verbose\":{},", scale_regions.verbose));
    headstr.push_str(&format!("\"bin avg type\":\"{}\",", scale_regions.avgtype));
    headstr.push_str(&format!(
        "\"missing data as zero\":{},",
        scale_regions.missingdata_as_zero
    ));
    let minthresh_str = scale_regions
        .minthresh
        .map_or_else(|| "null".to_string(), |value| value.to_string());
    let maxthresh_str = scale_regions
        .maxthresh
        .map_or_else(|| "null".to_string(), |value| value.to_string());
    if scale_regions.minthresh.is_some() || scale_regions.maxthresh.is_some() {
        headstr.push_str("\"thresholds applied\":true,");
    }
    headstr.push_str(
        &format!("\"min threshold\":{},\"max threshold\":{},\"scale\":{},\"skip zeros\":{},\"nan after end\":{},", minthresh_str, maxthresh_str, scale_regions.scale, scale_regions.skipzero, scale_regions.nan_after_end)
    );
    headstr.push_str(&format!("\"proc number\":{},", scale_regions.proc_number));
    headstr.push_str(&format!(
        "\"sort regions\":\"{}\",\"sort using\":\"{}\",",
        sortregions, sortusing
    ));
    if scale_regions.referencepoint.is_empty() {
        headstr.push_str(&format!(
            "\"startLabel\":\"{}\",\"endLabel\":\"{}\",",
            scale_regions.startlabel, scale_regions.endlabel
        ));
    }

    headstr.push_str(&format!(
        "\"unscaled 5 prime\":[{}],",
        (0..scale_regions.bwfiles)
            .map(|_| scale_regions.unscaled5prime)
            .collect::<Vec<_>>()
            .into_iter()
            .join(",")
    ));
    headstr.push_str(&format!(
        "\"unscaled 3 prime\":[{}],",
        (0..scale_regions.bwfiles)
            .map(|_| scale_regions.unscaled3prime)
            .collect::<Vec<_>>()
            .into_iter()
            .join(",")
    ));
    headstr.push_str(&format!(
        "\"group_labels\":[{}],",
        scale_regions
            .regionlabels
            .iter()
            .map(|label| format!("\"{}\"", label.replace('\\', "\\\\").replace('"', "\\\"")))
            .join(",")
    ));
    // Get cumulative sizes of regions
    let mut groupbounds: Vec<u32> = Vec::new();
    groupbounds.push(0);
    let mut cumsum: u32 = 0;
    assert_eq!(
        region_counts.len(),
        scale_regions.regionlabels.len(),
        "Region count and label lengths differ"
    );
    for count in region_counts {
        cumsum += count;
        groupbounds.push(cumsum);
    }
    let groupbounds = format!(
        "{}",
        groupbounds
            .iter()
            .map(|&x| x.to_string())
            .collect::<Vec<String>>()
            .join(",")
    );

    headstr.push_str(&format!("\"group_boundaries\":[{}],", groupbounds));
    // Sample labels
    headstr.push_str(&format!(
        "\"sample_labels\":[\"{}\"],",
        scale_regions.bwlabels.join("\",\"")
    ));
    headstr.push_str(&format!(
        "\"sample_kinds\":[\"{}\"],",
        scale_regions.sample_kinds.join("\",\"")
    ));
    headstr.push_str(&format!(
        "\"sample_parent_indices\":[{}],",
        scale_regions.sample_parent_indices.iter().join(",")
    ));
    headstr.push_str(&format!(
        "\"sample_group_indices\":[{}],",
        scale_regions.sample_group_indices.iter().join(",")
    ));
    headstr.push_str(&format!(
        "\"replicate_summary\":\"{}\",\"strand_summary\":\"{}\",\"absolute_values\":\"{}\",",
        scale_regions.replicate_summary,
        scale_regions.strand_summary,
        scale_regions.absolute_values
    ));
    headstr.push_str(&format!(
        "\"antisense_negated\":{},\"transform\":\"{}\",\"transform_pseudocount\":\"{}\",\"transform_scope\":\"{}\",",
        scale_regions.antisense_negated,
        scale_regions.transform,
        scale_regions.transform_pseudocount,
        scale_regions.transform_scope
    ));
    // Get cumulative sizes for sample boundaries
    let colsize_per_sample = scale_regions.cols_expected / scale_regions.bwfiles;
    let mut samplebounds: Vec<u64> = Vec::new();
    samplebounds.push(0);
    let mut cumsum: u64 = 0;
    for _ in 0..scale_regions.bwfiles {
        cumsum += colsize_per_sample as u64;
        samplebounds.push(cumsum);
    }
    let samplebounds = format!(
        "{}",
        samplebounds
            .iter()
            .map(|&x| x.to_string())
            .collect::<Vec<String>>()
            .join(",")
    );

    headstr.push_str(&format!("\"sample_boundaries\":[{}]", samplebounds));
    headstr.push_str("}\n");
    headstr
}
