from datetime import date
import io
import re
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import requests
import streamlit as st
from scipy import stats


NCBI_ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
NCBI_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
DEFAULT_SUPPLEMENT_TERMS = [
    "dietary supplement",
    "nutraceutical",
    "botanical",
    "herbal",
    "probiotic",
    "prebiotic",
    "vitamin",
    "mineral",
    "omega-3",
    "extract",
    "dietary ingredient",
    "formulation",
]
DEFAULT_DRUG_EXCLUSIONS = [
    "drug",
    "pharmaceutical",
    "chemotherapy",
    "antibiotic",
    "antiviral",
    "monoclonal antibody",
    "kinase inhibitor",
    "placebo-controlled drug",
]
CLINICAL_STUDY_QUERY = " OR ".join(
    [
        "clinical trial[Publication Type]",
        "randomized controlled trial[Publication Type]",
        "controlled clinical trial[Publication Type]",
        "clinical study[Title/Abstract]",
        "human trial[Title/Abstract]",
        "randomized[Title/Abstract]",
        "placebo[Title/Abstract]",
    ]
)


def split_terms(raw_terms):
    """Split comma/newline separated terms into clean unique values."""
    terms = []
    for term in re.split(r"[,\n]", raw_terms or ""):
        cleaned = term.strip()
        if cleaned and cleaned.lower() not in {existing.lower() for existing in terms}:
            terms.append(cleaned)
    return terms


def quote_pubmed_term(term, field="Title/Abstract"):
    escaped = term.replace('"', '')
    return f'"{escaped}"[{field}]'


def build_supplement_query(ingredient_terms, supplement_terms, drug_exclusions):
    """Build a PubMed query for same-day supplement clinical publications."""
    ingredient_query = " OR ".join(quote_pubmed_term(term) for term in ingredient_terms)
    supplement_query = " OR ".join(
        ["dietary supplements[MeSH Terms]"]
        + [quote_pubmed_term(term) for term in supplement_terms]
    )
    exclusion_query = " OR ".join(
        ["pharmaceutical preparations[MeSH Terms]"]
        + [quote_pubmed_term(term) for term in drug_exclusions]
    )

    required_blocks = [f"({supplement_query})", f"({CLINICAL_STUDY_QUERY})"]
    if ingredient_query:
        required_blocks.insert(0, f"({ingredient_query})")

    return " AND ".join(required_blocks) + f" NOT ({exclusion_query})"


def pubmed_esearch(query, publication_date, retmax, email=None, api_key=None):
    params = {
        "db": "pubmed",
        "term": query,
        "retmode": "json",
        "retmax": retmax,
        "sort": "pub date",
        "datetype": "pdat",
        "mindate": publication_date.strftime("%Y/%m/%d"),
        "maxdate": publication_date.strftime("%Y/%m/%d"),
    }
    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key

    response = requests.get(NCBI_ESEARCH_URL, params=params, timeout=30)
    response.raise_for_status()
    payload = response.json()
    return payload.get("esearchresult", {}).get("idlist", [])


def text_from_element(element, path):
    found = element.find(path)
    return "" if found is None or found.text is None else found.text.strip()


def pubmed_efetch(pmids, email=None, api_key=None):
    if not pmids:
        return []

    params = {
        "db": "pubmed",
        "id": ",".join(pmids),
        "retmode": "xml",
    }
    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key

    response = requests.get(NCBI_EFETCH_URL, params=params, timeout=30)
    response.raise_for_status()
    root = ET.fromstring(response.content)
    articles = []

    for article in root.findall(".//PubmedArticle"):
        citation = article.find(".//MedlineCitation")
        pubmed_data = article.find(".//PubmedData")
        if citation is None:
            continue

        pmid = text_from_element(citation, "PMID")
        title = " ".join(article.findtext(".//ArticleTitle", default="").split())
        abstract_parts = [
            " ".join(text.itertext()).strip()
            for text in article.findall(".//AbstractText")
        ]
        abstract = " ".join(part for part in abstract_parts if part)
        journal = text_from_element(article, ".//Journal/Title")
        pub_types = [node.text for node in article.findall(".//PublicationType") if node.text]
        mesh_terms = [
            descriptor.text
            for descriptor in article.findall(".//MeshHeading/DescriptorName")
            if descriptor.text
        ]
        keywords = [
            keyword.text for keyword in article.findall(".//Keyword") if keyword.text
        ]
        authors = []
        for author in article.findall(".//Author")[:6]:
            last = text_from_element(author, "LastName")
            initials = text_from_element(author, "Initials")
            collective = text_from_element(author, "CollectiveName")
            if collective:
                authors.append(collective)
            elif last:
                authors.append(f"{last} {initials}".strip())

        doi = ""
        if pubmed_data is not None:
            for article_id in pubmed_data.findall(".//ArticleId"):
                if article_id.attrib.get("IdType") == "doi" and article_id.text:
                    doi = article_id.text.strip()
                    break

        articles.append(
            {
                "PMID": pmid,
                "Title": title,
                "Journal": journal,
                "Authors": ", ".join(authors),
                "Publication Types": "; ".join(pub_types),
                "MeSH Terms": "; ".join(mesh_terms),
                "Keywords": "; ".join(keywords),
                "Abstract": abstract,
                "DOI": doi,
                "PubMed URL": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else "",
            }
        )
    return articles


def classify_supplement_article(
    article, supplement_terms, drug_exclusions, ingredient_terms=None
):
    """Apply a transparent text filter after PubMed retrieval."""
    ingredient_terms = ingredient_terms or []
    searchable_text = " ".join(
        [
            article.get("Title", ""),
            article.get("Abstract", ""),
            article.get("Publication Types", ""),
            article.get("MeSH Terms", ""),
            article.get("Keywords", ""),
        ]
    ).lower()
    supplement_evidence_terms = supplement_terms + ingredient_terms
    matched_supplement_terms = [
        term for term in supplement_evidence_terms if term.lower() in searchable_text
    ]
    matched_drug_terms = [
        term for term in drug_exclusions if term.lower() in searchable_text
    ]

    is_clinical = any(
        marker in searchable_text
        for marker in ["clinical trial", "randomized", "placebo", "clinical study", "human trial"]
    )
    return {
        "is_match": bool(matched_supplement_terms) and not matched_drug_terms and is_clinical,
        "matched_supplement_terms": matched_supplement_terms,
        "matched_drug_terms": matched_drug_terms,
        "is_clinical": is_clinical,
    }


def render_pubmed_monitor():
    st.title("Daily PubMed Supplement Clinical Study Monitor")
    st.markdown(
        "Search PubMed for clinical studies published on a selected day about dietary "
        "ingredients or supplement formulations, while excluding likely drug/pharmaceutical results."
    )

    with st.expander("Search configuration", expanded=True):
        col1, col2 = st.columns(2)
        with col1:
            publication_date = st.date_input("Publication date", value=date.today())
            ingredient_input = st.text_area(
                "Dietary ingredients or formulations to watch (comma or newline separated)",
                value="curcumin\nomega-3\nprobiotic\nashwagandha\nplant extract",
                height=140,
            )
            retmax = st.number_input(
                "Maximum PubMed records to review", min_value=1, max_value=200, value=50
            )
        with col2:
            supplement_input = st.text_area(
                "Supplement inclusion keywords",
                value="\n".join(DEFAULT_SUPPLEMENT_TERMS),
                height=140,
            )
            drug_exclusion_input = st.text_area(
                "Drug/pharmaceutical exclusion keywords",
                value="\n".join(DEFAULT_DRUG_EXCLUSIONS),
                height=140,
            )
            email = st.text_input("Optional NCBI contact email", value="")
            api_key = st.text_input("Optional NCBI API key", value="", type="password")

    ingredient_terms = split_terms(ingredient_input)
    supplement_terms = split_terms(supplement_input)
    drug_exclusions = split_terms(drug_exclusion_input)
    query = build_supplement_query(ingredient_terms, supplement_terms, drug_exclusions)

    with st.expander("PubMed query preview"):
        st.code(query, language="text")

    if st.button("Check PubMed for same-day supplement studies"):
        if not supplement_terms:
            st.error("Add at least one supplement inclusion keyword before searching.")
            return

        with st.spinner("Searching PubMed and screening records..."):
            try:
                pmids = pubmed_esearch(
                    query, publication_date, retmax, email=email or None, api_key=api_key or None
                )
                articles = pubmed_efetch(
                    pmids, email=email or None, api_key=api_key or None
                )
            except requests.RequestException as exc:
                st.error(f"PubMed request failed: {exc}")
                return
            except ET.ParseError as exc:
                st.error(f"PubMed returned XML that could not be parsed: {exc}")
                return

        screened_rows = []
        for article in articles:
            classification = classify_supplement_article(article, supplement_terms, drug_exclusions, ingredient_terms)
            if classification["is_match"]:
                screened_rows.append(
                    {
                        **article,
                        "Matched supplement terms": ", ".join(classification["matched_supplement_terms"]),
                        "Matched drug exclusions": ", ".join(classification["matched_drug_terms"]),
                    }
                )

        st.subheader(f"Results for {publication_date.isoformat()}")
        st.caption(f"PubMed returned {len(pmids)} candidate record(s); {len(screened_rows)} passed local supplement/drug screening.")

        if not screened_rows:
            st.info("No matching same-day supplement clinical studies were found with the current filters.")
            return

        results_df = pd.DataFrame(screened_rows)
        st.dataframe(
            results_df.drop(columns=["Abstract"], errors="ignore"),
            use_container_width=True,
            hide_index=True,
        )

        for row in screened_rows:
            with st.expander(row["Title"] or f"PMID {row['PMID']}"):
                st.write(f"**Journal:** {row['Journal']}")
                st.write(f"**Authors:** {row['Authors']}")
                st.write(f"**Publication types:** {row['Publication Types']}")
                if row["MeSH Terms"]:
                    st.write(f"**MeSH terms:** {row['MeSH Terms']}")
                if row["Keywords"]:
                    st.write(f"**Keywords:** {row['Keywords']}")
                st.write(f"**Matched supplement terms:** {row['Matched supplement terms']}")
                if row["DOI"]:
                    st.write(f"**DOI:** {row['DOI']}")
                st.write(f"**PubMed:** {row['PubMed URL']}")
                st.write(row["Abstract"] or "No abstract available from PubMed.")

        output = io.BytesIO()
        with pd.ExcelWriter(output, engine="openpyxl") as writer:
            results_df.to_excel(writer, index=False, sheet_name="PubMed supplement studies")
        output.seek(0)
        st.download_button(
            "Download PubMed results as Excel",
            data=output,
            file_name=f"pubmed_supplement_studies_{publication_date.isoformat()}.xlsx",
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        )


def render_effect_size_analyzer():
    st.title("Clinical Trial Effect Size Analyzer")
    st.markdown("""
    This tool calculates **t-value**, **p-value**, and **Cohen's d** from group statistics
    (mean, SD, and N), and provides an interpretation of potential significance.
    It also projects future trends assuming linear growth. Program belongs to VALENSA INTERNATIONAL
    """)

    st.header("📥 Input Parameters")

    parameter_name = st.text_input("Name of clinical parameter", value="Anterior Terminal Hair Count")

    n_active = st.number_input("Sample size: Active group (n1)", min_value=2, value=20)
    mean_active = st.number_input("Mean change: Active group at Day 90", value=11.0)
    sd_active = st.number_input("Standard deviation: Active group", value=18.28)
    baseline_active = st.number_input("Baseline value: Active group", value=121.4)

    n_placebo = st.number_input("Sample size: Placebo group (n2)", min_value=2, value=10)
    mean_placebo = st.number_input("Mean change: Placebo group at Day 90", value=1.9)
    sd_placebo = st.number_input("Standard deviation: Placebo group", value=16.22)
    baseline_placebo = st.number_input("Baseline value: Placebo group", value=124.2)

    project_to_day = st.number_input("Project data to how many total days?", min_value=90, value=180, step=30)
    current_day = 90

    file_name = st.text_input("Enter filename for Excel download (without extension)", value="trial_results")

    if st.button("Calculate"):
        mean_diff = mean_active - mean_placebo
        sp_squared = ((n_active - 1) * sd_active**2 + (n_placebo - 1) * sd_placebo**2) / (n_active + n_placebo - 2)
        sp = np.sqrt(sp_squared)
        t_value = mean_diff / (sp * np.sqrt(1/n_active + 1/n_placebo))
        df = n_active + n_placebo - 2
        p_value = stats.t.sf(np.abs(t_value), df) * 2
        cohen_d = mean_diff / sp

        if cohen_d < 0.2:
            interpretation = "Very small effect – unlikely to be clinically meaningful."
        elif cohen_d < 0.5:
            interpretation = "Small effect – borderline meaningful, may need more data or time."
        elif cohen_d < 0.8:
            interpretation = "Moderate effect – likely to become significant with more time or sample size."
        else:
            interpretation = "Large effect – highly likely to become statistically and clinically significant."

        growth_factor = project_to_day / current_day
        projected_active = mean_active * growth_factor
        projected_placebo = mean_placebo * growth_factor
        projected_diff = projected_active - projected_placebo
        projected_d = projected_diff / sp

        if projected_d < 0.2:
            proj_interpretation = "Projected effect likely to remain minimal."
        elif projected_d < 0.5:
            proj_interpretation = "Projected effect may still be borderline."
        elif projected_d < 0.8:
            proj_interpretation = "Projected effect likely to reach moderate significance."
        else:
            proj_interpretation = "Projected effect likely to reach strong significance."

        pct_change_active = (mean_active / baseline_active) * 100
        pct_change_placebo = (mean_placebo / baseline_placebo) * 100

        st.header("📊 Results")
        st.write(f"**Parameter:** {parameter_name}")
        st.write(f"**Mean Difference (Day 90):** {mean_diff:.2f} units")
        st.write(f"**Pooled Standard Deviation:** {sp:.2f}")
        st.write(f"**t-value:** {t_value:.2f}")
        st.write(f"**p-value (two-tailed):** {p_value:.3f}")
        st.write(f"**Cohen's d (Effect Size):** {cohen_d:.2f}")
        st.write(f"**% Change from Baseline (Active):** {pct_change_active:.2f}%")
        st.write(f"**% Change from Baseline (Placebo):** {pct_change_placebo:.2f}%")
        st.success(interpretation)

        st.header("📈 Projection to Day " + str(project_to_day))
        st.write(f"**Projected Mean Change (Active):** {projected_active:.2f}")
        st.write(f"**Projected Mean Change (Placebo):** {projected_placebo:.2f}")
        st.write(f"**Projected Mean Difference:** {projected_diff:.2f}")
        st.write(f"**Projected Cohen's d:** {projected_d:.2f}")
        st.success(proj_interpretation)

        df_output = pd.DataFrame({
            "Parameter": [parameter_name],
            "Day 90 Mean Difference": [mean_diff],
            "Pooled SD": [sp],
            "t-value": [t_value],
            "p-value": [p_value],
            "Cohen's d": [cohen_d],
            "% Change Active": [pct_change_active],
            "% Change Placebo": [pct_change_placebo],
            f"Projected Mean Difference (Day {project_to_day})": [projected_diff],
            f"Projected Cohen's d (Day {project_to_day})": [projected_d],
            "Interpretation": [interpretation],
            "Projected Interpretation": [proj_interpretation]
        })

        output = io.BytesIO()
        with pd.ExcelWriter(output, engine='openpyxl') as writer:
            df_output.to_excel(writer, index=False)
        output.seek(0)

        st.download_button(
            "📥 Download Results as Excel, COPYRIGHT A.PANDE@VALENSA.COM",
            data=output,
            file_name=f"{file_name}.xlsx",
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        )


def main():
    st.set_page_config(page_title="Clinical Significance & PubMed Supplement Monitor", layout="wide")
    tab_pubmed, tab_effect = st.tabs(["PubMed supplement monitor", "Effect size analyzer"])
    with tab_pubmed:
        render_pubmed_monitor()
    with tab_effect:
        render_effect_size_analyzer()


if __name__ == "__main__":
    main()
