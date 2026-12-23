import Link from "@/components/Link";
import ShowMoreItems from "@/components/ShowMoreItems";

type Props = {
  terms?: string[] | null;
};

/** hpo term links, with "show more" control if there are many */
export default function HpoTerms({ terms }: Props) {
  if (!terms?.length) return "–";
  return (
    <div className="flex flex-wrap gap-2">
      <ShowMoreItems
        limit={3}
        items={terms.map((term) => (
          <Link
            key={term}
            to={`https://hpo.jax.org/app/browse/term/${term.split(" ")[0]}`}
          >
            {term}
          </Link>
        ))}
      />
    </div>
  );
}
