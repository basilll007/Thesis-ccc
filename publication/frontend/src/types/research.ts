export type ViewId =
  | "workspace"
  | "intelligence"
  | "agents"
  | "literature"
  | "manuscript"
  | "experiments"
  | "validation"
  | "models";

export type BackendMode = "fastapi" | "repo-bridge" | "offline";

export interface HealthResponse {
  status: "ok" | "degraded";
  mode: BackendMode;
  repoRoot: string;
  gitHead: string;
  activeProject: string;
  fastApiUrl?: string | null;
  capabilities: {
    sse: boolean;
    compileTex: boolean;
    runControl: boolean;
    multiProject: boolean;
  };
}

export interface JournalProfile {
  id: string;
  name: string;
  article_type: string;
  publisher?: string;
  scope?: {
    core_requirement?: string;
    fit_for_this_project?: string;
    out_of_scope_traps?: string[];
  };
  section_order?: string[];
  limits?: {
    title_max_chars?: number;
    abstract_max_words?: number;
    abstract_allow_citations?: boolean;
    author_summary_min_words?: number;
    author_summary_max_words?: number;
    author_summary_person?: string;
    author_summary_tone?: string;
    heading_levels_max?: number;
    heading_case?: string;
    heading_numbered?: boolean;
  };
  reviewer_priorities?: string[];
}

export interface WorkspaceSummary {
  projectName: string;
  projectTitle: string;
  repoRoot: string;
  gitHead: string;
  coreGoal: string;
  journal: JournalProfile;
  stats: {
    n_workstreams: number;
    n_main_claims: number;
    n_supp_claims: number;
    n_excluded_claims: number;
    n_main_figures: number;
    n_verified_refs: number;
    n_experiments: number;
    n_runs: number;
  };
  readinessSummary: {
    overall: "GREEN" | "AMBER" | "RED";
    green: number;
    amber: number;
    red: number;
    blockingGaps: number;
    pendingApprovals: number;
  };
  workstreams: MindMapWorkstream[];
  narrativeArc: NarrativeArcStage[];
}

export interface FileEntry {
  name: string;
  path: string;
  kind: "directory" | "file";
  size: number;
  mtime: string;
  extension?: string;
  linkedClaims?: string[];
}

export interface FileContentResponse {
  path: string;
  name: string;
  kind: "text" | "image" | "pdf" | "binary";
  mimeType: string;
  size: number;
  content?: string;
  assetUrl?: string;
  sha256?: string;
  linkedClaims?: string[];
}

export interface NarrativeArcStage {
  stage: string;
  focus: string;
  claims: string[];
}

export interface MindMapWorkstream {
  id: string;
  title: string;
  source_doc: string;
  dataset: string;
  present: boolean;
  key_headings: string[];
  claim_ids: string[];
}

export interface MindMapData {
  schema_version: string;
  generated_at: string;
  repo_commit: string;
  project_title: string;
  target_journal: {
    id: string;
    name: string;
    article_type: string;
    scope_fit: string;
    out_of_scope_traps: string[];
  };
  core_research_goal: string;
  narrative_arc: NarrativeArcStage[];
  workstreams: MindMapWorkstream[];
  claims: {
    main: Array<{
      id: string;
      type: string;
      text: string;
      dataset: string;
      sample: string;
      test: string;
      uncertainty: string;
      approval: string;
      artifact: string;
    }>;
    supplement: Array<{
      id: string;
      type: string;
      text: string;
      sample: string;
      uncertainty: string;
    }>;
    excluded_do_not_cite: Array<{
      id: string;
      status: string;
      reason: string;
    }>;
  };
  figures: Array<{
    id: string;
    path: string;
    caption: string;
    status: string;
  }>;
  verified_references: Array<{
    key: string;
    status: string;
    doi: string;
  }>;
  stats: {
    n_workstreams: number;
    n_main_claims: number;
    n_supp_claims: number;
    n_excluded_claims: number;
    n_main_figures: number;
    n_verified_refs: number;
  };
}

export interface ClaimRecord {
  claim_id: string;
  claim_text: string;
  claim_type: string;
  evidence_artifact: string;
  producing_script: string;
  dataset_id: string;
  sample_count: string;
  statistical_test: string;
  uncertainty: string;
  git_commit: string;
  verification_status: "VERIFIED" | "PRELIMINARY" | "NOT_REPRODUCIBLE" | string;
  author_approval: "APPROVED" | "PENDING" | string;
  manuscript_use: "main" | "supplement" | "exclude" | string;
  text_sha256: string;
  artifact_sha256: string;
}

export interface ExperimentRecord {
  experiment_id: string;
  description: string;
  workstream: string;
  location: string;
  unit_of_inference: string;
  status: "VERIFIED" | "PRELIMINARY" | "FAILED" | "IN_PROGRESS" | "NOT_REPRODUCIBLE" | string;
  reason: string;
  used_in_manuscript: "yes" | "supplement" | "sensitivity only" | "no" | string;
}

export interface FigureRecord {
  figure_id: string;
  original_path: string;
  producing_script: string;
  data_source: string;
  config: string;
  caption: string;
  verification_status: string;
  use: string;
  submission_issues: string;
  git_commit: string;
  sha256: string;
  assetUrl: string;
}

export interface ReferenceRecord {
  key: string;
  doi: string;
  topic: string;
  supports: string;
  title: string;
  authors: string;
  year: string | number;
  venue: string;
  volume?: string;
  issue?: string;
  pages?: string;
  pmid?: string;
  publication_status: string;
  retraction_status: string;
  status: string;
  problems?: string;
  checked_on: string;
  abstract?: string;
  bibtex?: string;
}

export interface ReadinessCheckItem {
  requirement: string;
  state: "GREEN" | "AMBER" | "RED";
  action: string;
}

export interface EvidenceGapItem {
  id: number;
  category: "blocking_scope" | "blocking_wider" | "withdrawn_defect";
  title: string;
  detail: string;
}

export interface CritiqueDocument {
  id: string;
  title: string;
  path: string;
  content: string;
  excerpt: string;
}

export interface ValidationPayload {
  overallReadiness: "GREEN" | "AMBER" | "RED";
  overallSummary: string;
  articleType: string;
  checklist: ReadinessCheckItem[];
  reviewerRisks: Array<{ title: string; mitigation: string }>;
  evidenceGaps: EvidenceGapItem[];
  critiques: CritiqueDocument[];
  claimsSummary: {
    total: number;
    verified: number;
    preliminary: number;
    notReproducible: number;
    approved: number;
    pending: number;
    main: number;
    supplement: number;
    excluded: number;
  };
  approvalCommand: string;
}

export interface ModelPriceEntry {
  model: string;
  provider: "gemini" | "openai" | "local";
  family: string;
  inputPer1M: number;
  outputPer1M: number;
  note?: string;
}

export interface UsageEntry {
  stage: string;
  model: string;
  est_input?: number;
  input: number;
  output: number;
  usd: number;
  ok: boolean;
  seconds: number;
  at: string;
  error?: string;
}

export interface ModelsPayload {
  prices: ModelPriceEntry[];
  profiles: {
    manuscript: Record<string, unknown>;
    development: Record<string, unknown>;
  };
  credentials: {
    envFilePresent: boolean;
    geminiConfigured: boolean;
    openaiConfigured: boolean;
    vertexBlocked: boolean;
    note: string;
  };
  usage: {
    totalUsd: number;
    simulatedUsd?: number;
    totalInputTokens: number;
    totalOutputTokens: number;
    entries: UsageEntry[];
  };
}

export interface ManuscriptSection {
  id: string;
  name: string;
  startLine: number;
  endLine: number;
  wordCount: number;
  maxWords?: number;
  minWords?: number;
  hasFixedBlock: boolean;
  pendingCount: number;
  citationKeys: string[];
  figureRefs: string[];
}

export interface AntiSlopIssue {
  category: "cliche" | "hype" | "template" | "unitalicized_gene" | "em_dash_chain";
  severity: "warning" | "error";
  token: string;
  line: number;
  message: string;
}

export interface ManuscriptPayload {
  sourcePath: string;
  runId: string | null;
  isDraftModified: boolean;
  content: string;
  sections: ManuscriptSection[];
  fixedBlocks: Array<{ name: string; startLine: number; endLine: number }>;
  pendingMarkers: Array<{ line: number; text: string }>;
  antiSlop: {
    passed: boolean;
    score: number;
    issues: AntiSlopIssue[];
  };
  pdfAvailable: boolean;
  pdfUrl: string | null;
  revisions: Array<{
    id: string;
    label: string;
    timestamp: string;
    source: string;
  }>;
}

export interface CompileResult {
  ok: boolean;
  pdfUrl: string | null;
  compiledAt: string;
  durationMs: number;
  errors: string[];
  warnings: string[];
  log: string;
}

export type AgentExecutionStatus =
  | "idle"
  | "queued"
  | "running"
  | "paused"
  | "waiting_approval"
  | "completed"
  | "failed"
  | "skipped";

export interface AgentTelemetryEvent {
  id: string;
  seq?: number;
  timestamp: string;
  started_at?: string | null;
  runId: string;
  run_id?: string;
  wave: number;
  stage: string;
  agent: string;
  section?: string | null;
  status: AgentExecutionStatus;
  elapsedMs?: number | null;
  summary: string;
  tool?: string | null;
  artifactPath?: string | null;
  blocker?: string | null;
  usage?: {
    inputTokens: number;
    outputTokens: number;
    usd: number;
  };
}

export interface StudioEvent {
  schema?: "studio-event/1";
  seq: number;
  id?: string;
  run_id: string;
  runId?: string;
  timestamp: string;
  started_at?: string | null;
  agent: string;
  stage: string;
  section?: string | null;
  status: AgentExecutionStatus | string;
  summary: string;
  artifact_path?: string | null;
  artifactPath?: string | null;
  blocker?: string | null;
  usage?: {
    input_tokens?: number;
    output_tokens?: number;
    usd?: number;
  };
}

export interface FramingState {
  state: "none" | "proposed" | "accepted" | "invalid";
  artifact?: string | null;
  dossier?: string | null;
  reason?: string | null;
  by?: string | null;
  at?: string | null;
  writerInput?: string | null;
  nextSteps?: string[];
}

export type DialogueAbout = "framing" | "experiments" | "criticisms" | "references" | "";

export interface DialogueMessage {
  seq: number;
  at: string;
  role: "author" | "engine";
  kind: "note" | "question" | "answer" | "decision";
  by?: string;
  text: string;
  about?: DialogueAbout;
}

export interface DialogueResponse {
  messages: DialogueMessage[];
  waiting: boolean;
  ask: string;
}

export interface PostDialogueResponse {
  message?: DialogueMessage;
  stored?: DialogueMessage;
  answer?: DialogueMessage | null;
  messages?: DialogueMessage[];
  // Also tolerate a flat DialogueMessage returned directly
  seq?: number;
  at?: string;
  role?: "author" | "engine";
  kind?: "note" | "question" | "answer" | "decision";
  by?: string;
  text?: string;
  about?: DialogueAbout;
}

export interface DecisionRequest {
  by: string;
  decision: "accept" | "revise";
  note: string;
}

export type ProgrammePhase = "explore" | "experiment" | "draft";

export type LessonKind =
  | "model_failure"
  | "blocked_experiment"
  | "thin_topic"
  | "gate_rejection"
  | "author_revision";

export interface ProgrammeLesson {
  id: string;
  kind: LessonKind | string;
  stage?: string;
  what: string;
  do_next: string;
}

export interface RunOutcome {
  goal?: string | null;
  reached: boolean;
  what: string;
  lessons?: ProgrammeLesson[];
}

export interface CarryForwardItem {
  kind: "decision" | "dismissal" | "lesson" | "instruction" | string;
  id: string;
  summary: string;
  apply: boolean;
}

export interface CarryForwardProposal {
  from: string;
  goal: string;
  proposes: CarryForwardItem[];
}

export interface ProgrammeRunEntry {
  id?: string;
  run_id: string;
  name?: string | null;
  goal?: string | null;
  phase?: ProgrammePhase | null;
  continues?: string | null;
  status: string;
  at?: string | null;
  outcome?: RunOutcome | null;
  lessons?: ProgrammeLesson[];
}

export interface SatisfiedRecord {
  topic?: string;
  by?: string;
  at?: string;
  note?: string;
  with?: string;
}

export interface ProgrammeResponse {
  runs: ProgrammeRunEntry[];
  satisfied: {
    experiments: SatisfiedRecord | null;
  };
}

export interface RunSummary {
  runId: string;
  run_id?: string;
  path: string;
  status:
    | "idle"
    | "proposing"
    | "running"
    | "paused"
    | "waiting"
    | "waiting_approval"
    | "completed"
    | "failed"
    | "empty";
  configMode?: string;
  backend?: string;
  createdAt?: string;
  updatedAt?: string;
  totalUsd: number;
  spendCapUsd?: number;
  hasPdf: boolean;
  hasTex: boolean;
  hasOverleafZip: boolean;
  artifactCount: number;
  events: AgentTelemetryEvent[];
  usage: UsageEntry[];
  framing?: FramingState | null;
}

export interface ExperimentDatasetResponse {
  datasetId: string;
  title: string;
  sourceFile: string;
  description: string;
  rows: Record<string, string | number | boolean | null>[];
}

export interface InspectorTarget {
  kind: "claim" | "experiment" | "figure" | "reference" | "workstream" | "agent" | "file" | "gap";
  id: string;
  title: string;
  subtitle?: string;
  data: unknown;
}
