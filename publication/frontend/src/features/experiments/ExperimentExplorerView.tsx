import React, { useState } from "react";
import { SegmentedControl } from "@/components/ui/primitives";
import { useWorkspace } from "@/store/workspaceStore";
import { DATASET_CHARTS } from "./datasetCharts";
import { ExperimentPortfolioPanel } from "./ExperimentPortfolioPanel";
import { FigureGallery } from "./FigureGallery";
import { QuantitativePanel } from "./QuantitativePanel";
import { TriageMatrix } from "./TriageMatrix";

type SubView = "charts" | "triage" | "portfolio" | "figures";

export function ExperimentExplorerView() {
  const { experiments, figures } = useWorkspace();
  const [view, setView] = useState<SubView>("charts");

  return (
    <div className="flex h-full min-h-0 flex-col">
      <header className="flex shrink-0 flex-wrap items-center border-b border-line bg-surface px-5 py-3">
        <SegmentedControl
          value={view}
          onChange={setView}
          className="flex-wrap"
          options={[
            { value: "charts", label: "Ablations & Calibration", count: Object.keys(DATASET_CHARTS).length },
            { value: "triage", label: "Triage Matrix", count: experiments.length },
            { value: "portfolio", label: "Portfolio & Stop Criteria" },
            { value: "figures", label: "Figures & PLOS Audit", count: figures.length },
          ]}
        />
      </header>
      <div className="min-h-0 flex-1">
        {view === "charts" && <QuantitativePanel />}
        {view === "triage" && <TriageMatrix />}
        {view === "portfolio" && <ExperimentPortfolioPanel />}
        {view === "figures" && <FigureGallery />}
      </div>
    </div>
  );
}
