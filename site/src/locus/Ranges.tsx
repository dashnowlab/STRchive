import type {
  ComponentProps,
  CSSProperties,
  ReactElement,
  ReactNode,
} from "react";
import { Fragment, useEffect, useRef, useState } from "react";
import Popover from "@/components/Popover";
import Cited from "@/locus/Cited";
import { IconChevronRight } from "@tabler/icons-react";
import clsx from "clsx";

/** one row of a locus's allele ranges */
export type AlleleRange = {
  framework: string;
  allele_class: string;
  penetrance: string | null;
  motif: string[];
  phenotype: string[] | null;
  range: (number | null)[];
  details: ComponentProps<typeof Cited>["value"];
};

type Props = {
  /** ranges of locus */
  ranges: AlleleRange[];
};

/** order classes are listed in */
const classOrder = [
  "Benign",
  "Intermediate",
  "Premutation",
  "Pathogenic",
  "Risk",
  "Modifier",
];

/** color of each class */
const classColor: Record<string, string> = {
  Benign: "var(--color-primary)",
  Intermediate: "var(--color-tertiary)",
  Premutation: "var(--color-tertiary)",
  Pathogenic: "var(--color-secondary)",
  Risk: "var(--color-secondary)",
  Modifier: "var(--color-gray)",
};

/** percent of track width used by scale, rest holds range numbers */
const plotEnd = 80;

/** size of open-end arrow, in px */
const arrow = 9;

/** corner radius of bars, in px */
const radius = 2;

/** bar fill/border for a range */
const barStyle = ({
  allele_class,
  penetrance,
}: Pick<AlleleRange, "allele_class" | "penetrance">): CSSProperties => {
  const color = classColor[allele_class] ?? "var(--color-gray)";
  const stripes = `repeating-linear-gradient(135deg, ${color} 0 3px, color-mix(in oklab, ${color} 28%, transparent) 3px 6px)`;
  if (
    allele_class === "Premutation" ||
    (allele_class === "Pathogenic" && penetrance === "Reduced")
  )
    return { background: stripes, border: `1px solid ${color}`, color };
  if (allele_class === "Risk" || allele_class === "Modifier")
    return { border: `2px solid ${color}`, color };
  return { background: color, color };
};

/** format range as text, e.g. 5–44, 600+, ≤32 */
const rangeText = ([min, max]: (number | null)[]) => {
  if (min === null || min === undefined) return `≤${max?.toLocaleString()}`;
  if (max === null || max === undefined) return `${min.toLocaleString()}+`;
  if (min === max) return min.toLocaleString();
  return `${min.toLocaleString()}–${max.toLocaleString()}`;
};

/** short label for range, e.g. Pathogenic · FXTAS */
const label = ({ allele_class, phenotype }: AlleleRange) =>
  [allele_class, phenotype?.join(", ")].filter(Boolean).join(" · ");

/** secondary facts about range */
const facts = (range: AlleleRange) =>
  [
    `${range.framework} framework`,
    `motif ${range.motif.join(", ")}`,
    range.penetrance && `${range.penetrance.toLowerCase()} penetrance`,
  ]
    .filter(Boolean)
    .join(" · ");

/**
 * log(1 + value) scale, so 0 sits at origin and larger values behave like a
 * log scale
 */
const makeScale = (ranges: AlleleRange[]) => {
  const values = ranges
    .flatMap(({ range }) => range)
    .filter((value) => typeof value === "number");
  const log = (value: number) => Math.log10(1 + value);
  const max =
    log(Math.max(...values)) *
    (ranges.some(({ range }) => range[1] === null) ? 1.12 : 1.02);
  /** value to percent of track width */
  const percent = (value: number) =>
    Math.max(0, Math.min(1, log(value) / (max || 1))) * plotEnd;
  /** 0, then powers of 10 */
  const ticks = [0];
  for (let power = 1; log(10 ** power) <= max; power++) ticks.push(10 ** power);
  return { percent, ticks };
};

type Scale = ReturnType<typeof makeScale>;

/** chart of a locus's allele ranges, grouped by class */
export default function Ranges({ ranges }: Props) {
  /** whether details list is open */
  const [open, setOpen] = useState(false);
  /** range whose details entry to highlight */
  const [highlight, setHighlight] = useState<number | null>(null);
  /** details entry elements, by range index */
  const entries = useRef<Record<number, HTMLLIElement | null>>({});

  /** scroll to highlighted entry once details are open */
  useEffect(() => {
    if (highlight === null) return;
    entries.current[highlight]?.scrollIntoView({
      block: "nearest",
      behavior: "smooth",
    });
    const timeout = window.setTimeout(() => setHighlight(null), 1500);
    return () => window.clearTimeout(timeout);
  }, [highlight]);

  if (!ranges.length) return "–";

  /** keep original index, for keys and details lookup */
  const rows = ranges
    .map((range, index) => ({ ...range, index }))
    .sort(
      (a, b) =>
        classOrder.indexOf(a.allele_class) -
          classOrder.indexOf(b.allele_class) ||
        (a.range[0] ?? -1) - (b.range[0] ?? -1),
    );
  const classes = classOrder
    .map((allele_class) => ({
      allele_class,
      rows: rows.filter((row) => row.allele_class === allele_class),
    }))
    .filter(({ rows }) => rows.length);

  /** only show columns that tell rows apart */
  const show = {
    phenotype:
      new Set(rows.flatMap(({ phenotype }) => phenotype ?? [])).size > 1,
    motif: new Set(rows.map(({ motif }) => motif.join(","))).size > 1,
  };
  const columns = [
    "Class",
    ...(show.phenotype ? ["Phenotype"] : []),
    ...(show.motif ? ["Motif"] : []),
    "",
  ];
  const headers = columns.length > 2;

  /** grid rows each class group spans, below headers if shown */
  const groups = classes.map((group, index) => {
    const start =
      (headers ? 2 : 1) +
      classes.slice(0, index).reduce((sum, { rows }) => sum + rows.length, 0);
    return { ...group, start, end: start + group.rows.length };
  });
  /** grid row of axis, after last group */
  const axisRow = groups.at(-1)?.end ?? 1;

  const scale = makeScale(rows);
  const withDetails = rows.filter(({ details }) => details?.length);

  /** open details at a range's entry */
  const showDetails = (index: number) => {
    if (!ranges[index]?.details?.length) return;
    setOpen(true);
    setHighlight(index);
  };

  return (
    <div className="flex flex-col gap-2">
      <div
        className="grid items-center gap-x-4 text-sm/normal"
        style={{
          gridTemplateColumns: columns
            .map((_, index) =>
              index === columns.length - 1
                ? "minmax(8rem, 1fr)"
                : "minmax(0, max-content)",
            )
            .join(" "),
        }}
      >
        {headers &&
          columns.map((column, index) => (
            <div
              key={index}
              className="self-end pb-1 text-xs font-medium tracking-wider text-dark-gray uppercase"
            >
              {column}
            </div>
          ))}

        {groups.map(({ allele_class, rows, start, end }) => {
          return (
            <ClassGroup
              key={allele_class}
              allele_class={allele_class}
              start={start}
              end={end}
            >
              {rows.flatMap((row, offset) => {
                let gridColumn = 2;
                const cell = (
                  content: ReactElement | string,
                  className = "",
                ) => (
                  <div
                    className={clsx("min-w-0 py-1", className)}
                    style={{
                      gridRow: start + offset,
                      gridColumn: gridColumn++,
                    }}
                  >
                    {content}
                  </div>
                );
                return [
                  show.phenotype &&
                    cell(row.phenotype?.join(", ") ?? "", "wrap-break-word"),
                  show.motif &&
                    cell(row.motif.join(", "), "font-mono text-xs break-all"),
                  cell(
                    <Popover
                      button={false}
                      content={
                        <>
                          <strong>
                            {label(row)} &nbsp; {rangeText(row.range)}
                          </strong>
                          <span className="text-sm text-dark-gray">
                            {facts(row)}
                          </span>
                        </>
                      }
                    >
                      <Track
                        range={row}
                        scale={scale}
                        onClick={() => showDetails(row.index)}
                      />
                    </Popover>,
                  ),
                ]
                  .filter(Boolean)
                  .map((element, index) => (
                    <Fragment key={`${row.index}-${index}`}>{element}</Fragment>
                  ));
              })}
            </ClassGroup>
          );
        })}

        <Axis scale={scale} gridRow={axisRow} gridColumn={columns.length} />
      </div>

      {!!withDetails.length && (
        <div className="flex flex-col gap-2 border-t-2 border-gray/10 pt-2">
          <button
            type="button"
            className="flex items-center gap-2 self-start font-medium"
            aria-expanded={open}
            onClick={() => setOpen(!open)}
          >
            <IconChevronRight
              className={clsx(
                "text-gray transition-transform",
                open && "rotate-90",
              )}
            />
            Details
            <span className="text-sm font-regular text-dark-gray">
              {withDetails.length} range{withDetails.length > 1 ? "s" : ""}
            </span>
          </button>
          {open && (
            <ul className="flex flex-col gap-2 text-sm/normal">
              {withDetails.map((row) => (
                <li
                  key={row.index}
                  ref={(element) => {
                    entries.current[row.index] = element;
                  }}
                  className={clsx(
                    "grid grid-cols-[1.5rem_1fr] gap-2 rounded-sm px-1 py-0.5",
                    highlight === row.index && "bg-light-gray",
                  )}
                  style={{
                    transition:
                      highlight === row.index ? "none" : "background-color 1s",
                  }}
                >
                  <span
                    className="mt-1 h-3 w-6"
                    style={{
                      ...barStyle(row),
                      borderRadius: radius,
                      boxSizing: "border-box",
                    }}
                  />
                  <div>
                    <strong>
                      {label(row)} &nbsp; {rangeText(row.range)}
                    </strong>{" "}
                    <span className="text-dark-gray">{facts(row)}</span>
                    <div>
                      <Cited value={row.details} />
                    </div>
                  </div>
                </li>
              ))}
            </ul>
          )}
        </div>
      )}
    </div>
  );
}

type ClassGroupProps = {
  allele_class: string;
  /** first grid row of group */
  start: number;
  /** grid row after last row of group */
  end: number;
  children: ReactNode;
};

/** class label spanning its rows, then the rows */
const ClassGroup = ({
  allele_class,
  start,
  end,
  children,
}: ClassGroupProps) => (
  <>
    <div
      className="flex gap-2 self-stretch py-1 font-bold"
      style={{ gridRow: `${start} / ${end}`, gridColumn: 1 }}
    >
      {end - start > 1 && (
        <span
          className="border-l-2 opacity-50"
          style={{ borderColor: classColor[allele_class] }}
        />
      )}
      {allele_class}
    </div>
    {children}
  </>
);

type TrackProps = {
  range: AlleleRange;
  scale: Scale;
  onClick: () => void;
} & Omit<ComponentProps<"div">, "onClick">;

/** bar for one range on shared scale, with range numbers at end */
const Track = ({ range, scale, onClick, ...props }: TrackProps) => {
  const [min, max] = range.range;
  const openMin = min === null || min === undefined;
  const openMax = max === null || max === undefined;
  const start = openMin ? 0 : scale.percent(min);
  const end = openMax ? plotEnd : scale.percent(max);
  const style = barStyle(range);

  /** bar position, leaving room for arrows at open ends */
  let left = `${start}%`;
  let width = `calc(${end - start}% - ${(Number(openMin) + Number(openMax)) * arrow}px)`;
  if (openMin) left = `calc(${start}% + ${arrow}px)`;
  /** give single-value ranges a nominal width */
  if (!openMin && !openMax && end - start < 0.6) {
    left = `calc(${(start + end) / 2}% - 2px)`;
    width = "4px";
  }

  return (
    <div
      aria-label={`${label(range)}, ${rangeText(range.range)}`}
      {...props}
      className="relative h-6 cursor-pointer"
      onClick={onClick}
    >
      {scale.ticks.map((tick) => (
        <div
          key={tick}
          className="absolute -inset-y-1 w-px bg-gray/20"
          style={{ left: `${scale.percent(tick)}%` }}
        />
      ))}
      {openMin && (
        <div
          className="absolute top-[3px] size-0 border-y-transparent"
          style={{
            left: `${start}%`,
            borderTopWidth: arrow,
            borderBottomWidth: arrow,
            borderRight: `${arrow}px solid ${style.color}`,
          }}
        />
      )}
      <div
        className="absolute top-1 h-4"
        style={{
          ...style,
          left,
          width,
          boxSizing: "border-box",
          borderRadius: [
            openMin ? 0 : radius,
            openMax ? 0 : radius,
            openMax ? 0 : radius,
            openMin ? 0 : radius,
          ]
            .map((value) => `${value}px`)
            .join(" "),
        }}
      />
      {openMax && (
        <div
          className="absolute top-[3px] size-0 border-y-transparent"
          style={{
            left: `calc(${end}% - ${arrow}px)`,
            borderTopWidth: arrow,
            borderBottomWidth: arrow,
            borderLeft: `${arrow}px solid ${style.color}`,
          }}
        />
      )}
      <span
        className="absolute top-1/2 -translate-y-1/2 text-xs whitespace-nowrap text-dark-gray tabular-nums"
        style={{ left: `calc(${end}% + 6px)` }}
      >
        {rangeText(range.range)}
      </span>
    </div>
  );
};

type AxisProps = {
  scale: Scale;
  gridRow: number;
  gridColumn: number;
};

/** x axis with ticks and label */
const Axis = ({ scale, gridRow, gridColumn }: AxisProps) => (
  <div
    className="relative h-10 border-t border-black text-xs text-dark-gray tabular-nums"
    style={{ gridRow, gridColumn }}
  >
    {scale.ticks.map((tick) => (
      <span
        key={tick}
        className="absolute top-1 -translate-x-1/2"
        style={{ left: `${scale.percent(tick)}%` }}
      >
        {tick.toLocaleString()}
      </span>
    ))}
    <span
      className="absolute top-5 -translate-x-1/2"
      style={{ left: `${plotEnd / 2}%` }}
    >
      Units (log scale)
    </span>
  </div>
);
