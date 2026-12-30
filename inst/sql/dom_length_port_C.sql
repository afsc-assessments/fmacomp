SELECT
    obsint.debriefed_length.species,
    obsint.debriefed_length.nmfs_area AS area,
    obsint.debriefed_length.year AS year,
    TO_CHAR(obsint.debriefed_length.haul_offload_date, 'MM') AS month,
    obsint.debriefed_length.haul_offload_date AS HDAY,
    obsint.debriefed_length.cruise,
    obsint.debriefed_length.permit,
    obsint.debriefed_length.vessel,
    CASE
        WHEN obsint.debriefed_length.gear IN (1,2,3,4) THEN 'TRW'
        WHEN obsint.debriefed_length.gear IN (6)       THEN 'POT'
        WHEN obsint.debriefed_length.gear IN (5,7,9,10,11,68,8) THEN 'HAL'
    END AS GEAR,
    CONCAT('P', TO_CHAR(obsint.debriefed_length.port_join)) AS haul_join,
    obsint.debriefed_length.landing_report_id,
    CASE
        WHEN obsint.debriefed_length.sex = 'F' THEN '1'
        WHEN obsint.debriefed_length.sex = 'M' THEN '2'
        WHEN obsint.debriefed_length.sex = 'U' THEN '3'
    END AS sex,
    obsint.debriefed_length.length,
    SUM(obsint.debriefed_length.frequency) AS SUM_FREQUENCY,
    MAX(norpac_views.atl_landing_mgm_id.round_weight_metric_tons) AS TONS_LANDED
FROM
    norpac_views.atl_landing_mgm_id
    INNER JOIN obsint.debriefed_length
      ON obsint.debriefed_length.landing_report_id = norpac_views.atl_landing_mgm_id.report_id
WHERE
    norpac_views.atl_landing_mgm_id.species_group_code
    -- insert catch_species
    AND obsint.debriefed_length.species
    -- insert species
    AND obsint.debriefed_length.nmfs_area
    -- insert region
    AND obsint.debriefed_length.year >= 2011
    AND obsint.debriefed_length.year
    -- insert max_pc_year
    AND obsint.debriefed_length.port_join IS NOT NULL
    AND obsint.debriefed_length.landing_report_id IS NOT NULL
    AND norpac_views.atl_landing_mgm_id.round_weight_metric_tons > 0
    AND obsint.debriefed_length.gear IN (1,2,3,4,5,6,7,8,9,10,11,68)
GROUP BY
    obsint.debriefed_length.species,
    obsint.debriefed_length.nmfs_area,
    obsint.debriefed_length.year,
    TO_CHAR(obsint.debriefed_length.haul_offload_date, 'MM'),
    obsint.debriefed_length.haul_offload_date,
    obsint.debriefed_length.cruise,
    obsint.debriefed_length.permit,
    obsint.debriefed_length.vessel,
    obsint.debriefed_length.gear,
    obsint.debriefed_length.port_join,
    obsint.debriefed_length.landing_report_id,
    obsint.debriefed_length.sex,
    obsint.debriefed_length.length