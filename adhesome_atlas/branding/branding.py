"""Display institutional identity without modifying original logo assets."""
import base64
from html import escape
import streamlit as st
from data import ROOT


BRANDING_ROOT = ROOT / 'branding'


def descriptors():
    path = BRANDING_ROOT / 'Global Health and Infectious Diseas.txt'
    return [line.strip() for line in path.read_text(encoding='utf-8-sig').splitlines() if line.strip()] if path.exists() else []


def identity_banner():
    lines = descriptors()
    logos = []
    for name, mime, label in [('Logo.jpeg', 'image/jpeg', 'Global Health and Infectious Diseases Research Group, KCCR'),
                              ('Synergy_NGS2025.png', 'image/png', 'Synergy-NGS 2025')]:
        path = BRANDING_ROOT / name
        if path.exists():
            encoded = base64.b64encode(path.read_bytes()).decode('ascii')
            logos.append(f'<img src="data:{mime};base64,{encoded}" alt="{escape(label)}" title="{escape(label)}">')
    if not lines and not logos:
        return
    title = f'<div class="identity-title">{escape(lines[0])}</div>' if lines else ''
    detail = ''.join(f'<div class="identity-detail">{escape(line)}</div>' for line in lines[1:] if not line.lower().startswith('created by'))
    st.markdown('''<style>
    .atlas-identity{display:flex;flex-direction:column;align-items:center;text-align:center;gap:14px;padding:12px 20px 24px;color:var(--atlas-deep);background:#fff}
    .identity-logos{display:flex;align-items:center;justify-content:center;gap:28px;flex-shrink:0}
    .identity-logos img{width:82px;height:82px;object-fit:contain;background:white;border-radius:4px}
    .identity-logos img[alt="Synergy-NGS 2025"]{width:112px;height:112px;background:var(--atlas-deep);border-radius:8px}
    .identity-title{font-weight:650;font-size:1rem;line-height:1.4;letter-spacing:-.015em}
    .identity-detail{font-size:.82rem;color:var(--atlas-muted);margin-top:5px;line-height:1.5;max-width:700px}
    @media(max-width:760px){.atlas-identity{padding:6px 8px 20px;gap:12px}.identity-logos{gap:22px}.identity-logos img{width:64px;height:64px}.identity-logos img[alt="Synergy-NGS 2025"]{width:88px;height:88px}.identity-title{font-size:.88rem}.identity-detail{font-size:.76rem}}
    </style>''' + f'<div class="atlas-identity"><div class="identity-logos">{"".join(logos)}</div><div>{title}{detail}</div></div>', unsafe_allow_html=True)


def creator_credit():
    for line in descriptors():
        if line.lower().startswith('created by'):
            st.caption(line)
