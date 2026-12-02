import { useEffect, useState } from "react";
import { BotAvatar } from "bot-avatars";

const IDLE_MS = 25000;

export default function HeroCompanion() {
  const [sleeping, setSleeping] = useState(false);

  useEffect(() => {
    let timer: ReturnType<typeof setTimeout>;
    let lastActivity = Date.now();
    const checkIdle = () => {
      const remaining = IDLE_MS - (Date.now() - lastActivity);
      if (remaining > 0) timer = setTimeout(checkIdle, remaining);
      else setSleeping(true);
    };
    const wake = () => {
      lastActivity = Date.now();
      setSleeping(false);
      clearTimeout(timer);
      timer = setTimeout(checkIdle, IDLE_MS);
    };
    timer = setTimeout(checkIdle, IDLE_MS);
    window.addEventListener("pointermove", wake, { passive: true });
    window.addEventListener("pointerdown", wake, { passive: true });
    window.addEventListener("keydown", wake);
    return () => {
      clearTimeout(timer);
      window.removeEventListener("pointermove", wake);
      window.removeEventListener("pointerdown", wake);
      window.removeEventListener("keydown", wake);
    };
  }, []);

  return (
    <button
      type="button"
      className="hero-companion-button"
      aria-label="Say hello to the companion"
      onClick={(event) => {
        setSleeping(false);
        if (event.target === event.currentTarget) {
          event.currentTarget.querySelector("canvas")?.click();
        }
      }}
    >
      <BotAvatar
        type="star"
        size="100%"
        color="#ed1c24"
        ink="#11110f"
        shading="smooth"
        face="eyes"
        hat="none"
        brightness={1}
        saturation={1.15}
        highlight={0.65}
        shadow={0.32}
        spread={1.8}
        state={sleeping ? "sleeping" : "default"}
        interactive
        theme="light"
        speed={0.85}
        turn={0.45}
        depth={0.5}
        jumpHeight={14}
        jumpSquashEase="soft"
        jumpSquash={0.85}
        jumpSpin={0}
        jumpEvery={0}
        aria-hidden="true"
      />
    </button>
  );
}
