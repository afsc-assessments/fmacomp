SELECT
      CASE
        WHEN norpac.DEBRIEFED_LENGTH.GEAR IN (1,2,3,4) THEN 'TRW'
        WHEN norpac.DEBRIEFED_LENGTH.GEAR IN (6)       THEN 'POT'
        WHEN norpac.DEBRIEFED_LENGTH.GEAR IN (5,7,9,10,11,68,8) THEN 'HAL'
      END                                                    AS GEAR,
      CONCAT('H', TO_CHAR(norpac.DEBRIEFED_SPCOMP.HAUL_JOIN)) AS HAUL_JOIN,
      TO_CHAR(norpac.DEBRIEFED_SPCOMP.HAUL_DATE, 'MM')       AS MONTH,
      TO_CHAR(norpac.DEBRIEFED_SPCOMP.HAUL_DATE, 'YYYY')     AS YEAR,
      norpac.DEBRIEFED_LENGTH.SPECIES                        AS SPECIES,
      norpac.DEBRIEFED_SPCOMP.EXTRAPOLATED_NUMBER            AS NUMB,
      norpac.DEBRIEFED_SPCOMP.CRUISE                         AS CRUISE,
      norpac.DEBRIEFED_SPCOMP.PERMIT                         AS PERMIT,
      norpac.DEBRIEFED_SPCOMP.EXTRAPOLATED_WEIGHT            AS EXTRAPOLATED_WEIGHT,
      CASE
        WHEN norpac.DEBRIEFED_LENGTH.SEX = 'F' THEN '1'
        WHEN norpac.DEBRIEFED_LENGTH.SEX = 'M' THEN '2'
        WHEN norpac.DEBRIEFED_LENGTH.SEX = 'U' THEN '3'
      END                                                    AS SEX,
      norpac.DEBRIEFED_LENGTH.LENGTH                         AS LENGTH,
      SUM(norpac.DEBRIEFED_LENGTH.FREQUENCY)                 AS sum_frequency,
      norpac.DEBRIEFED_HAUL.NMFS_AREA                        AS AREA,
      norpac.DEBRIEFED_HAUL.CATCHER_BOAT_ADFG                AS VES_AKR_ADFG,
      'DOMESTIC'                                             AS SOURCE
FROM norpac.DEBRIEFED_HAUL
  INNER JOIN norpac.DEBRIEFED_SPCOMP
    ON norpac.DEBRIEFED_HAUL.HAUL_JOIN = norpac.DEBRIEFED_SPCOMP.HAUL_JOIN
  INNER JOIN norpac.DEBRIEFED_LENGTH
    ON norpac.DEBRIEFED_HAUL.HAUL_JOIN = norpac.DEBRIEFED_LENGTH.HAUL_JOIN
WHERE norpac.DEBRIEFED_HAUL.NMFS_AREA
      -- insert region
  AND norpac.DEBRIEFED_SPCOMP.SPECIES
      -- insert species
  AND norpac.DEBRIEFED_LENGTH.SPECIES
      -- insert species
  AND norpac.DEBRIEFED_SPCOMP.HAUL_DATE
      -- insert max_haul_date
  AND norpac.DEBRIEFED_SPCOMP.EXTRAPOLATED_WEIGHT > 0
  AND norpac.DEBRIEFED_SPCOMP.EXTRAPOLATED_NUMBER > 0
  AND norpac.DEBRIEFED_LENGTH.GEAR IN (1,2,3,4,5,6,7,8,9,10,11,68)
GROUP BY
      norpac.DEBRIEFED_LENGTH.GEAR,
      norpac.DEBRIEFED_SPCOMP.HAUL_JOIN,
      TO_CHAR(norpac.DEBRIEFED_SPCOMP.HAUL_DATE, 'MM'),
      TO_CHAR(norpac.DEBRIEFED_SPCOMP.HAUL_DATE, 'YYYY'),
      norpac.DEBRIEFED_LENGTH.SPECIES,
      norpac.DEBRIEFED_SPCOMP.EXTRAPOLATED_NUMBER,
      norpac.DEBRIEFED_SPCOMP.CRUISE,
      norpac.DEBRIEFED_SPCOMP.PERMIT,
      norpac.DEBRIEFED_SPCOMP.EXTRAPOLATED_WEIGHT,
      norpac.DEBRIEFED_LENGTH.SEX,
      norpac.DEBRIEFED_LENGTH.LENGTH,
      norpac.DEBRIEFED_HAUL.NMFS_AREA,
      norpac.DEBRIEFED_HAUL.CATCHER_BOAT_ADFG
