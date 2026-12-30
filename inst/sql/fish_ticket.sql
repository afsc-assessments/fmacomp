SELECT
    REPLACE(CONCAT(CONCAT(council.comprehensive_ft.adfg_h_ticket_type,
                          council.comprehensive_ft.adfg_h_ticket_year),
                   council.comprehensive_ft.adfg_h_pre_print_ticket), ' ', '') AS fish_ticket_no,
    council.comprehensive_ft.adfg_h_date_landed AS DELIVERY_DATE,
    council.comprehensive_ft.adfg_h_adfg_number AS DELIVERING_VESSEL,
    SUM(council.comprehensive_ft.adfg_i_whole_pounds * 0.000453592) AS tons
FROM
    council.comprehensive_ft
WHERE
    council.comprehensive_ft.akfin_species_code
    -- insert species
    AND council.comprehensive_ft.akfin_year > 1998
    AND council.comprehensive_ft.akfin_year
    -- insert max_ft_year
GROUP BY
    REPLACE(CONCAT(CONCAT(council.comprehensive_ft.adfg_h_ticket_type,
                          council.comprehensive_ft.adfg_h_ticket_year),
                   council.comprehensive_ft.adfg_h_pre_print_ticket), ' ', ''),
    council.comprehensive_ft.adfg_h_date_landed,
    council.comprehensive_ft.adfg_h_adfg_number
