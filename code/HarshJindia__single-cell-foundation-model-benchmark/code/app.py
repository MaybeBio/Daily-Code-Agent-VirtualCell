"""Interactive dashboard for the aggregate benchmark; no raw data required."""
import pandas as pd
import streamlit as st

from benchmark_data import REPORTS, METRICS, DONOR_COUNTS, load_results, summarize, hosted_runtime

st.set_page_config(page_title="Single-cell foundation model benchmark", layout="wide")


@st.cache_data
def results():
    return load_results()


df = results()
summary = summarize(df)
st.title("Single-cell foundation model benchmark")
st.caption("Harshit Jindia | Public healthy lung atlas | Exploratory donor-held-out evaluation")
view = st.sidebar.radio(
    "View", ["Overview", "Model comparison", "Donor-level results", "Computational efficiency"]
)
st.sidebar.download_button(
    "Scientific report (PDF)", (REPORTS / "foundation_model_report.pdf").read_bytes(),
    file_name="foundation_model_report.pdf", mime="application/pdf",
)
st.sidebar.download_button(
    "Fold metrics (CSV)", (REPORTS / "fold_metrics.csv").read_bytes(),
    file_name="fold_metrics.csv", mime="text/csv",
)
st.sidebar.caption("All charts are based on the completed 24 evaluations.")

if view == "Overview":
    a, b, c = st.columns(3)
    a.metric("Benchmark cells", "62,160")
    b.metric("Donors", 3)
    c.metric("Configurations", 8)
    st.write("Five methods were evaluated using a standardized class-weighted logistic regression classifier. The two local baselines were fitted on training donors only; the three hosted representations were evaluated at native dimensions and after training-only reduction to 50 dimensions.")
    st.subheader("Mean performance across donors")
    table = summary[["Model"] + [m + "_mean" for m in METRICS]].copy()
    for c in table.columns[1:]:
        table[c] = (table[c] * 100).round(2)
    st.dataframe(table, hide_index=True, use_container_width=True)
    st.write("The highest mean accuracy was 88.68% for scGPT (50D), compared with 88.24% for PCA.")
    st.info("Three donors and one source study; overlapping training corpora may limit interpretation of hosted-model generalization.")

elif view == "Model comparison":
    metric = st.selectbox("Metric", METRICS)
    selected = st.multiselect("Configurations", df["Model"].unique().tolist(),
                              default=df["Model"].unique().tolist())
    subset = df[df["Model"].isin(selected)]
    if subset.empty:
        st.warning("Select at least one configuration.")
    else:
        scores = summarize(subset).set_index("Model")[[metric + "_mean"]]
        st.bar_chart(scores * 100)
        st.dataframe(
            summarize(subset)[["Model", metric + "_mean", metric + "_std"]],
            hide_index=True, use_container_width=True,
        )
        st.caption("Bars show unweighted donor means in percent. The table reports proportions and sample SD across three donors.")

elif view == "Donor-level results":
    metric = st.selectbox("Metric", METRICS, index=2)
    wide = df.pivot(index="Model", columns="Test_donor", values=metric) * 100
    wide.columns = [f"Donor {i}" for i in wide.columns]
    st.bar_chart(wide)
    st.dataframe(wide.round(2), use_container_width=True)
    st.caption("Each donor is held out once. The other two donors train the downstream classifier.")
    st.table(pd.DataFrame({"Donor": list(DONOR_COUNTS), "Test cells": list(DONOR_COUNTS.values())}))

else:
    runtime = hosted_runtime(df)
    st.subheader("Hosted representations: runtime per donor fold")
    st.bar_chart(runtime)
    st.dataframe(runtime.round(2), use_container_width=True)
    st.caption("Seconds; includes downstream classifier fitting and, for 50D, dimensionality reduction. Hosted embedding retrieval and original pretraining costs are excluded.")
    st.subheader("Native versus 50-dimensional runtime ratio")
    ratio = (runtime["Native"] / runtime["50D"]).rename("Native / 50D")
    st.table(ratio.round(2).to_frame())
    st.write("PCA and scVI are excluded from this runtime chart because they learn representations from expression data locally; their timings are not directly comparable.")
