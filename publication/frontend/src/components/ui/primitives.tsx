import React from "react";
import { AlertCircle, Inbox, Loader2 } from "lucide-react";
import { cn } from "@/lib/utils";

type ButtonVariant = "primary" | "secondary" | "ghost" | "danger" | "outline";
type ButtonSize = "xs" | "sm" | "md";

export interface ButtonProps extends React.ButtonHTMLAttributes<HTMLButtonElement> {
  variant?: ButtonVariant;
  size?: ButtonSize;
}

export const Button = React.forwardRef<HTMLButtonElement, ButtonProps>(
  ({ className, variant = "secondary", size = "sm", ...props }, ref) => {
    const variants: Record<ButtonVariant, string> = {
      primary:
        "bg-accent text-white dark:text-slate-950 font-medium hover:opacity-90 shadow-xs",
      secondary:
        "bg-elevated text-ink border border-line hover:border-line-strong hover:bg-panel",
      outline:
        "bg-transparent text-ink border border-line-strong hover:bg-elevated",
      ghost:
        "bg-transparent text-ink-secondary hover:text-ink hover:bg-elevated/70",
      danger:
        "bg-danger/12 text-danger border border-danger/30 hover:bg-danger/20",
    };
    const sizes: Record<ButtonSize, string> = {
      xs: "h-6 px-2 text-[11px] rounded-md gap-1",
      sm: "h-7.5 px-2.5 text-xs rounded-md gap-1.5",
      md: "h-9 px-3.5 text-xs rounded-lg gap-2",
    };
    return (
      <button
        ref={ref}
        className={cn(
          "inline-flex items-center justify-center whitespace-nowrap transition-colors duration-150 cursor-pointer disabled:opacity-45 disabled:pointer-events-none focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-accent/50",
          variants[variant],
          sizes[size],
          className
        )}
        {...props}
      />
    );
  }
);
Button.displayName = "Button";

type BadgeTone = "neutral" | "verified" | "warning" | "danger" | "accent" | "violet";

export function Badge({
  children,
  tone = "neutral",
  className,
}: {
  children: React.ReactNode;
  tone?: BadgeTone;
  className?: string;
}) {
  const tones: Record<BadgeTone, string> = {
    neutral: "bg-elevated text-ink-secondary border-line",
    verified: "bg-verified/12 text-verified border-verified/25",
    warning: "bg-warning/12 text-warning border-warning/25",
    danger: "bg-danger/12 text-danger border-danger/25",
    accent: "bg-accent-soft text-accent border-accent/25",
    violet: "bg-violet/12 text-violet border-violet/25",
  };
  return (
    <span
      className={cn(
        "inline-flex items-center gap-1 rounded-md border px-1.5 py-0.5 text-[11px] font-medium leading-tight tracking-tight",
        tones[tone],
        className
      )}
    >
      {children}
    </span>
  );
}

export function StatusDot({
  tone = "neutral",
  pulse = false,
  className,
}: {
  tone?: BadgeTone;
  pulse?: boolean;
  className?: string;
}) {
  const colors: Record<BadgeTone, string> = {
    neutral: "bg-ink-muted",
    verified: "bg-verified",
    warning: "bg-warning",
    danger: "bg-danger",
    accent: "bg-accent",
    violet: "bg-violet",
  };
  return (
    <span
      className={cn(
        "inline-block h-2 w-2 rounded-full shrink-0",
        colors[tone],
        pulse && "animate-signal",
        className
      )}
    />
  );
}

export function Surface({
  children,
  className,
}: {
  children: React.ReactNode;
  className?: string;
}) {
  return (
    <div className={cn("rounded-xl border border-line bg-surface", className)}>
      {children}
    </div>
  );
}

export function PanelHeader({
  title,
  subtitle,
  actions,
  className,
}: {
  title: React.ReactNode;
  subtitle?: React.ReactNode;
  actions?: React.ReactNode;
  className?: string;
}) {
  return (
    <div
      className={cn(
        "flex items-center justify-between gap-3 border-b border-line px-4 py-2.5 shrink-0",
        className
      )}
    >
      <div className="min-w-0">
        <div className="text-[13px] font-semibold tracking-tight text-ink truncate">
          {title}
        </div>
        {subtitle && (
          <div className="text-[11px] text-ink-muted truncate mt-0.5">{subtitle}</div>
        )}
      </div>
      {actions && <div className="flex items-center gap-1.5 shrink-0">{actions}</div>}
    </div>
  );
}

export function LoadingState({ label = "Loading scientific artifacts…" }: { label?: string }) {
  return (
    <div className="flex h-full min-h-[220px] flex-col items-center justify-center gap-2.5 text-ink-muted">
      <Loader2 className="h-5 w-5 animate-spin text-accent" />
      <span className="text-xs font-medium">{label}</span>
    </div>
  );
}

export function EmptyState({
  icon,
  title,
  description,
  action,
}: {
  icon?: React.ReactNode;
  title: string;
  description: string;
  action?: React.ReactNode;
}) {
  return (
    <div className="flex h-full min-h-[220px] flex-col items-center justify-center px-6 py-10 text-center">
      <div className="mb-3 flex h-10 w-10 items-center justify-center rounded-xl border border-line bg-panel text-ink-muted">
        {icon ?? <Inbox className="h-4.5 w-4.5" />}
      </div>
      <h3 className="text-sm font-semibold text-ink">{title}</h3>
      <p className="mt-1 max-w-md text-xs leading-relaxed text-ink-muted">{description}</p>
      {action && <div className="mt-4">{action}</div>}
    </div>
  );
}

export function ErrorState({
  title = "Unable to load data",
  message,
  onRetry,
}: {
  title?: string;
  message: string;
  onRetry?: () => void;
}) {
  return (
    <div className="flex h-full min-h-[220px] flex-col items-center justify-center px-6 py-10 text-center">
      <div className="mb-3 flex h-10 w-10 items-center justify-center rounded-xl border border-danger/30 bg-danger/10 text-danger">
        <AlertCircle className="h-5 w-5" />
      </div>
      <h3 className="text-sm font-semibold text-ink">{title}</h3>
      <p className="mt-1 max-w-md font-mono text-[11px] text-ink-secondary">{message}</p>
      {onRetry && (
        <Button className="mt-4" onClick={onRetry}>
          Retry request
        </Button>
      )}
    </div>
  );
}

export function SegmentedControl<T extends string>({
  value,
  onChange,
  options,
  className,
}: {
  value: T;
  onChange: (val: T) => void;
  options: Array<{ value: T; label: string; count?: number }>;
  className?: string;
}) {
  return (
    <div
      className={cn(
        "inline-flex items-center rounded-lg border border-line bg-panel p-0.5",
        className
      )}
    >
      {options.map((opt) => {
        const active = opt.value === value;
        return (
          <button
            key={opt.value}
            type="button"
            onClick={() => onChange(opt.value)}
            className={cn(
              "inline-flex items-center gap-1.5 rounded-md px-2.5 py-1 text-[11px] font-medium transition-all cursor-pointer",
              active
                ? "bg-surface text-ink shadow-xs"
                : "text-ink-muted hover:text-ink"
            )}
          >
            <span>{opt.label}</span>
            {opt.count !== undefined && (
              <span className="tabular-nums text-[10px] opacity-70">{opt.count}</span>
            )}
          </button>
        );
      })}
    </div>
  );
}
