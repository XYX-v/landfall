export function EmptyStage({
  title,
  body,
  showSkeleton,
}: {
  title: string;
  body: string;
  showSkeleton?: boolean;
}) {
  return (
    <div className="pane">
      <div className="pane-head">
        <span>{title}</span>
      </div>
      <div className="stage">
        {showSkeleton ? (
          <div className="skeleton" aria-hidden="true">
            <div className="skel-line" />
            <div className="skel-line" style={{ width: "72%" }} />
            <div className="skel-line" style={{ width: "46%" }} />
          </div>
        ) : (
          <p>{body}</p>
        )}
      </div>
    </div>
  );
}
