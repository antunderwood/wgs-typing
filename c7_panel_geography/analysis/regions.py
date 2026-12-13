"""Country to world region, for BioSample geo_loc_name values (text before ':').

Regions: EUR Europe, NAM USA and Canada, LAM Latin America and Caribbean,
SSA sub-Saharan Africa, MENA North Africa and Middle East, SAS South Asia,
EAS East and South-East Asia, OCE Oceania, CAS Central Asia and Caucasus.
"North" is EUR plus NAM. Values not listed (NULL, missing, not provided, typos)
map to None and are never drawn.
"""
R = {
 "EUR": "United Kingdom,Denmark,France,Italy,Sweden,Finland,Switzerland,Ireland,Germany,Spain,Portugal,Belgium,Poland,Netherlands,Romania,Lithuania,Czech Republic,Czechia,Croatia,Estonia,Austria,Luxembourg,Slovenia,Norway,Ukraine,Iceland,Russia,Belarus,Hungary,Cyprus,Greece,Latvia,Slovakia,Bulgaria,Serbia,Bosnia and Herzegovina,North Macedonia,Macedonia,Albania,Malta,Moldova,Montenegro,Kosovo,Faroe Islands,Scotland,England,Wales,Northern Ireland,Jersey,Guernsey,Isle of Man,Liechtenstein,Monaco,Andorra,San Marino,Greenland",
 "NAM": "USA,Canada",
 "LAM": "Peru,Chile,Brazil,Ecuador,Colombia,Mexico,Argentina,Uruguay,Paraguay,Bolivia,Venezuela,Guatemala,Honduras,Nicaragua,El Salvador,Costa Rica,Panama,Cuba,Haiti,Dominican Republic,Jamaica,Trinidad and Tobago,Puerto Rico,Guyana,Suriname,French Guiana,Barbados,Bahamas,Belize,Grenada,Saint Lucia,Martinique,Guadeloupe,Curacao,Aruba,Dominica,Saint Kitts and Nevis,Saint Vincent and the Grenadines,Antigua and Barbuda",
 "SSA": "Kenya,Ethiopia,Tanzania,Botswana,Uganda,Mali,Gambia,Malawi,South Africa,Burkina Faso,Ghana,Mozambique,Nigeria,Senegal,Cameroon,Zambia,Zimbabwe,Rwanda,Burundi,Democratic Republic of the Congo,Republic of the Congo,Congo,Cote d'Ivoire,Ivory Coast,Niger,Guinea,Guinea-Bissau,Sierra Leone,Liberia,Togo,Benin,Madagascar,Namibia,Angola,Somalia,Sudan,South Sudan,Chad,Central African Republic,Gabon,Eritrea,Djibouti,Lesotho,Eswatini,Swaziland,Mauritius,Mauritania,Equatorial Guinea,Cape Verde,Comoros,Seychelles,Reunion,Mayotte",
 "MENA": "Egypt,United Arab Emirates,Israel,Tunisia,Qatar,Morocco,Lebanon,Saudi Arabia,Iran,Iraq,Jordan,Kuwait,Oman,Bahrain,Yemen,Syria,Turkey,Algeria,Libya,Palestine,West Bank,Gaza Strip",
 "SAS": "India,Bangladesh,Pakistan,Sri Lanka,Nepal,Bhutan,Afghanistan,Maldives",
 "EAS": "China,Japan,Taiwan,Viet Nam,Vietnam,South Korea,Korea,Thailand,Indonesia,Malaysia,Myanmar,Cambodia,Laos,Philippines,Singapore,Hong Kong,Mongolia,North Korea,Brunei,Timor-Leste,Macau",
 "OCE": "New Zealand,Australia,Papua New Guinea,Fiji,Samoa,Tonga,Vanuatu,Solomon Islands,New Caledonia,French Polynesia,Guam,Kiribati,Micronesia",
 "CAS": "Georgia,Kazakhstan,Uzbekistan,Kyrgyzstan,Tajikistan,Turkmenistan,Armenia,Azerbaijan",
}
COUNTRY = {c: r for r, cs in R.items() for c in cs.split(",")}
NORTH = {"EUR", "NAM"}


def region(geo):
    return COUNTRY.get((geo or "").split(":")[0].strip())
