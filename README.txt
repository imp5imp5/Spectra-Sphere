SPECTRA SPHERE v7 - трассировщик лучей для ZX Spectrum 48K
==========================================================

Запуск
  raydemo.tap - загрузить в эмулятор 48K, LOAD "" (автозапуск).

Файлы
  raytrace.z80   исходник демки (sjasmplus 1.24)
  model.py       точная модель на Python: что должно быть на экране
  gen.py         таблицы: gtab, sqt, exptab, phtab, nmtab (карта нормалей
                 и подгонка освещения по фазам, в памяти с 0xCC00)
  gen_dither.py  фон и цвета: bg, pattab, ramptab, bgdom (.bin) (numpy, Pillow)
  make_tap.py    сборка raydemo.tap из raydemo.bin, nmtab.bin и bg.bin
  verify.py      сверка экрана эмулятора с моделью байт в байт + кадры/с
  zprof.py       точный профиль по тактам (путь к sjasmplus внутри файла)
  run.py         запуск без окна, снимок экрана в frame.png
  *.bin          готовые таблицы и raydemo.bin, собранные из этих исходников

Сборка
  python gen_dither.py        (нужно только при смене фона/цветов)
  python gen.py               (нужно только при смене сцены)
  sjasmplus raytrace.z80      -> raydemo.bin
  python make_tap.py          -> raydemo.tap

Проверка (пакет zx: pip install zx)
  python verify.py            должно закончиться строкой PASS
  python zprof.py [кадров]    профиль, по умолчанию полный оборот (128)
