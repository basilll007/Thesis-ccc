import React from "react";
import { Search, X } from "lucide-react";
import { cn } from "@/lib/utils";

export function SearchField({
  value,
  onChange,
  onSubmit,
  placeholder,
  resultLabel,
  className,
}: {
  value: string;
  onChange: (v: string) => void;
  onSubmit?: () => void;
  placeholder: string;
  resultLabel?: string;
  className?: string;
}) {
  return (
    <div
      className={cn(
        "flex h-7.5 items-center gap-1.5 rounded-lg border border-line bg-panel px-2 focus-within:border-accent/60! focus-within:ring-2 focus-within:ring-accent/25",
        className
      )}
    >
      <Search className="h-3.5 w-3.5 shrink-0 text-ink-muted" />
      <input
        type="text"
        value={value}
        aria-label={placeholder}
        placeholder={placeholder}
        onChange={(e) => onChange(e.target.value)}
        onKeyDown={(e) => {
          if (e.key === "Enter") onSubmit?.();
          if (e.key === "Escape") onChange("");
        }}
        className="min-w-0 flex-1 bg-transparent text-xs text-ink outline-none placeholder:text-ink-muted"
      />
      {value && resultLabel && (
        <span className="shrink-0 text-[10.5px] tabular-nums text-ink-muted" aria-live="polite">
          {resultLabel}
        </span>
      )}
      {value && (
        <button
          type="button"
          aria-label="Clear search"
          onClick={() => onChange("")}
          className="cursor-pointer rounded text-ink-muted hover:text-ink"
        >
          <X className="h-3.5 w-3.5" />
        </button>
      )}
    </div>
  );
}

export function FilterPill({
  active,
  onClick,
  children,
  count,
  title,
}: {
  active: boolean;
  onClick: () => void;
  children: React.ReactNode;
  count?: number;
  title?: string;
}) {
  return (
    <button
      type="button"
      aria-pressed={active}
      title={title}
      onClick={onClick}
      className={cn(
        "inline-flex h-6 cursor-pointer items-center gap-1.5 whitespace-nowrap rounded-full border px-2.5 text-[11px] font-medium transition-colors focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-accent/50",
        active
          ? "border-accent/40! bg-accent-soft text-accent"
          : "border-line bg-transparent text-ink-secondary hover:border-line-strong! hover:text-ink"
      )}
    >
      {children}
      {count !== undefined && <span className="text-[10px] tabular-nums opacity-70">{count}</span>}
    </button>
  );
}

export function SwitchPill({
  checked,
  onChange,
  label,
  count,
  danger,
}: {
  checked: boolean;
  onChange: (v: boolean) => void;
  label: string;
  count: number;
  danger?: boolean;
}) {
  return (
    <button
      type="button"
      role="switch"
      aria-checked={checked}
      onClick={() => onChange(!checked)}
      className={cn(
        "inline-flex h-6 cursor-pointer items-center gap-1.5 whitespace-nowrap rounded-full border pl-1 pr-2.5 text-[11px] font-medium transition-colors focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-accent/50",
        checked
          ? danger
            ? "border-danger/45! bg-danger/12 text-danger"
            : "border-line-strong! bg-elevated text-ink"
          : "border-line text-ink-muted hover:text-ink"
      )}
    >
      <span
        className={cn(
          "relative h-3.5 w-6 rounded-full transition-colors",
          checked ? (danger ? "bg-danger" : "bg-accent") : "bg-line-strong"
        )}
      >
        <span
          className={cn(
            "absolute left-0.5 top-0.5 h-2.5 w-2.5 rounded-full bg-surface transition-transform",
            checked && "translate-x-2.5"
          )}
        />
      </span>
      {label}
      <span className="text-[10px] tabular-nums opacity-70">{count}</span>
    </button>
  );
}
