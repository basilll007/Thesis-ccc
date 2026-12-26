import React, { useState } from "react";
import { LoadingState } from "@/components/ui/primitives";
import { useWorkspace } from "@/store/workspaceStore";
import { readProfile } from "./costModel";
import { CostEstimator, type ProfileId } from "./CostEstimator";
import { CredentialPanel } from "./CredentialPanel";
import { RoutingMatrix, type Routing } from "./RoutingMatrix";
import { UsagePanel } from "./UsagePanel";

export function ModelControlCenterView() {
  const { models } = useWorkspace();
  const [overrides, setOverrides] = useState<Partial<Routing>>({});
  const [profileId, setProfileId] = useState<ProfileId>("manuscript");

  if (!models) return <LoadingState label="Loading model configuration…" />;

  const profile = readProfile(models.profiles[profileId]);
  const routing: Routing = {
    writer: profile.writerModel || "gemini-4-carbon",
    critic: profile.criticModel || "gemini-helium",
    outline: "gemini-4-neon",
    development: "stub",
    ...overrides,
  };

  return (
    <div className="@container h-full overflow-y-auto">
      <div className="mx-auto max-w-7xl px-5 py-5">
        <p className="max-w-prose text-xs leading-relaxed text-ink-secondary">
          Plan model choices and cost before a run. Nothing here changes a file or starts a run: the settings that
          apply are in <span className="font-mono">publication/config/{profileId}.yaml</span>.
        </p>
        <div className="mt-5 grid grid-cols-1 items-start gap-5 @4xl:grid-cols-2">
          <div className="space-y-5">
            <RoutingMatrix
              models={models}
              profile={profile}
              routing={routing}
              onChange={(role, model) => setOverrides((o) => ({ ...o, [role]: model }))}
            />
            <CredentialPanel credentials={models.credentials} />
          </div>
          <div className="space-y-5">
            <CostEstimator
              models={models}
              routing={routing}
              profile={profile}
              profileId={profileId}
              onProfileChange={(p) => {
                setProfileId(p);
                setOverrides({});
              }}
            />
            <UsagePanel models={models} />
          </div>
        </div>
      </div>
    </div>
  );
}
